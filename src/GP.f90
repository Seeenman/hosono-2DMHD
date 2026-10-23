module GP

    use definitions, only: ndim, qp, qp_pi, max_string_length, xdir, ydir, north, south, east, west, nfaces
    use readParamFile, only: readParamFile_int, readParamFile_quadPrecisionReal
    use linAlgQuadPrecision, only: linAlgQuadPrecision_leastSquares

    implicit none

    private

    ! public variables
    public :: GP_maxRadius
    public :: GP_nPred
    public :: GP_nStenc
    public :: GP_nQuadrature
    public :: GP_nPredMax
    public :: GP_nStencMax
    public :: GP_nQuadratureMax
    public :: GP_predictionVectors
    public :: GP_quadratureWeights
    public :: GP_stencIdxs
    public :: GP_ell

    ! public routines
    public :: GP_init
    public :: GP_finalize
    public :: GP_sqExpPredVect

    ! Gaussian Process Global variables
    integer :: GP_maxRadius
    integer:: GP_nStencMax, GP_nPredMax, GP_nQuadratureMax
    integer, allocatable, dimension(:) :: GP_nStenc, GP_nPred, GP_nQuadrature
    integer, allocatable :: GP_stencIdxs(:,:,:)
    real, allocatable :: GP_predictionVectors(:,:,:,:)
    real, allocatable, dimension(:,:) :: GP_quadraturePoints, GP_quadratureWeights

    ! length scale of the squared exponential kernel, in the units of the domain
    real(qp) :: GP_ell

contains

    subroutine GP_init(paramfile)
        ! subroutine:   GP_init
        ! purpose:      
        ! 
        ! Inputs:       
        !               
        ! Outputs:      
        ! ------------------------------------------------------------
        implicit none
        character(len=max_string_length), intent(in) :: paramfile
        ! local variables
        ! cen: centers of the stencil cells in units of dx and dy
        real(qp), allocatable :: cen(:,:), XXstr(:,:), predVect(:,:), quadraturePoints(:), targetCen(:,:)
        logical, allocatable :: averaged(:,:), targetAvg(:,:)
        real(qp), dimension(ndim) :: domainBeg, domainEnd, nGrid, dl
        integer :: i, j, rr, counter
        integer :: nq, np, ns

        write(*,*) "=============================================================="
        write(*,*) "Initializing Gaussian Process variables:"
        write(*,*) "--------------------------------------------------------------"

        domainBeg(xdir) = readParamFile_quadPrecisionReal(paramfile, "grid_xBeg")
        domainEnd(xdir) = readParamFile_quadPrecisionReal(paramfile, "grid_xEnd")
        domainBeg(ydir) = readParamFile_quadPrecisionReal(paramfile, "grid_yBeg")
        domainEnd(ydir) = readParamFile_quadPrecisionReal(paramfile, "grid_yEnd")
        nGrid(xdir) = readParamFile_int(paramfile, "grid_Nx")
        nGrid(ydir) = readParamFile_int(paramfile, "grid_Ny")
        dl(xdir) = (domainEnd(xdir)-domainBeg(xdir))/nGrid(xdir)
        dl(ydir) = (domainEnd(ydir)-domainBeg(ydir))/nGrid(ydir)
        ! Length scale of the squared exponential kernel, in the same units as
        ! the domain. It is held fixed as the grid is refined: with ell/delta
        ! held fixed instead, the prediction vectors would be identical on every
        ! grid and wouldn't reproduce polynomials exactly, which leaves an error
        ! that stops the convergence rate short of the order of the method (2nd
        ! order for the GPCT weights, see GPCT.f90).
        GP_ell = readParamFile_quadPrecisionReal(paramfile, "GP_ell")
        if (GP_ell <= 0.0_qp) then
            write(*,*) "==================================================================="
            write(*,*) "GP_ell must be positive, it is set to ", REAL(GP_ell)
            write(*,*) "==================================================================="
            stop
        end if
        print*, "ell: ", REAL(GP_ell)
        print*, "ell/min(dx,dy): ", REAL(GP_ell/MINVAL(dl))

        GP_maxRadius = readParamFile_int(paramfile, "GP_maxRadius")
        allocate(GP_nStenc(GP_maxRadius))
        allocate(GP_nQuadrature(GP_maxRadius))
        allocate(GP_nPred(GP_maxRadius))
        do rr = 1,GP_maxRadius
            GP_nStenc(rr) = 1+2*rr*(rr+1) ! number of cells in the GP stencil at each order
            GP_nQuadrature(rr) = rr+1 ! number of quadrature points per face
            GP_nPred(rr) = 4*GP_nQuadrature(rr) ! number of points at which we need to predict (all of the quadrature points)
        end do
        GP_nStencMax = GP_nStenc(GP_maxRadius)
        GP_nQuadratureMax = GP_nQuadrature(GP_maxRadius)
        GP_nPredMax = GP_nPred(GP_maxRadius)

        ! fill in GP stencil indices
        allocate(GP_stencIdxs(ndim, GP_nStencMax, GP_maxRadius))
        GP_stencIdxs = 0
        do rr=1,GP_maxRadius
            counter=0
            do i=-rr, rr
                do j=-rr, rr
                    if (ABS(i)+ABS(j)<=rr) then
                        counter = counter + 1
                        GP_stencIdxs(:,counter,rr) = [i,j]
                    end if
                end do
            end do
        end do

        ! Allocate quadrature coordinates and quadrature weights
        ! based on GP_maxRadius
        allocate(GP_quadraturePoints(GP_nQuadratureMax, GP_maxRadius))
        allocate(GP_quadratureWeights(GP_nQuadratureMax, GP_maxRadius))
        allocate(GP_predictionVectors(GP_nStencMax, GP_nQuadratureMax, nfaces, GP_maxRadius))
        GP_quadraturePoints = 0.0 !TODO this might let some bugs through silently
        GP_quadratureWeights = 0.0
        GP_predictionVectors = 0.0

        do rr=1,GP_maxRadius
            nq = GP_nQuadrature(rr)
            ns = GP_nStenc(rr)
            np = GP_nPred(rr)
            ! fill in GP training inputs: cell averages over the stencil
            allocate(cen(ndim, ns), averaged(ndim, ns))
            allocate(XXstr(ndim, np))
            allocate(quadraturePoints(nq))
            cen = REAL(GP_stencIdxs(:, 1:ns, rr), qp)
            averaged = .true.

            ! set quadrature coordinates and quadrature weights
            ! NOTE: quadarature weights don't have to be quadruple precision
            if (rr == 1) then
                ! GP radius of 1
                ! GP spatial order of accuracy = 2*1+1 = 3
                ! use 4th order, 2 point quadrature rule
                quadraturePoints(1) = 1.0_qp/2.0_qp/SQRT(3.0_qp)
                quadraturePoints(2) = -quadraturePoints(1)
                GP_quadratureWeights(1, rr) = 1.0/2.0
                GP_quadratureWeights(2, rr) = GP_quadratureWeights(1, rr)
            else if (rr == 2) then
                ! GP radius of 2
                ! GP spatial order of accuracy = 2*2+1 = 5
                ! use 6th order, 3 point quadrature rule
                quadraturePoints(1) = 1.0_qp/2.0_qp*SQRT(3.0_qp/5.0_qp)
                quadraturePoints(2) = 0.0_qp
                quadraturePoints(3) = -quadraturePoints(1)
                GP_quadratureWeights(1, rr) = 5.0/18.0
                GP_quadratureWeights(2, rr) = 8.0/18.0
                GP_quadratureWeights(3, rr) = GP_quadratureWeights(1, rr)
            else if (rr == 3) then
                ! GP radius of 3
                ! GP spatial order of accuracy = 2*3+1 = 7
                ! use 8th order, 4 point quadrature rule
                quadraturePoints(1) = 1.0_qp/2.0_qp*SQRT(3.0_qp/7.0_qp+2.0_qp/7.0_qp*SQRT(6.0_qp/5.0_qp))
                quadraturePoints(2) = 1.0_qp/2.0_qp*SQRT(3.0_qp/7.0_qp-2.0_qp/7.0_qp*SQRT(6.0_qp/5.0_qp))
                quadraturePoints(3) = -quadraturePoints(2)
                quadraturePoints(4) = -quadraturePoints(1)
                GP_quadratureWeights(1, rr) = (18.0-SQRT(30.0))/72.0
                GP_quadratureWeights(2, rr) = (18.0+SQRT(30.0))/72.0
                GP_quadratureWeights(3, rr) = GP_quadratureWeights(2, rr)
                GP_quadratureWeights(4, rr) = GP_quadratureWeights(1, rr)
            else
                error stop ": GP radius larger than 3 not currently supported"
            end if

            ! fill in GP test outputs based on quadrature points
            ! upper face
            XXstr(xdir, (north-1)*nq+1:north*nq) = quadraturePoints*dl(xdir)
            XXstr(ydir, (north-1)*nq+1:north*nq) = dl(ydir)/2.0_qp
            ! lower face
            XXstr(xdir, (south-1)*nq+1:south*nq) = quadraturePoints*dl(xdir)
            XXstr(ydir, (south-1)*nq+1:south*nq) = -dl(ydir)/2.0_qp
            ! right face
            XXstr(xdir, (east-1)*nq+1:east*nq) = dl(xdir)/2.0_qp
            XXstr(ydir, (east-1)*nq+1:east*nq) = quadraturePoints*dl(ydir)
            ! left face
            XXstr(xdir, (west-1)*nq+1:west*nq) = -dl(xdir)/2.0_qp
            XXstr(ydir, (west-1)*nq+1:west*nq) = quadraturePoints*dl(ydir)

            ! prediction vectors of the pointwise values at the quadrature points.
            ! GP_sqExpPredVect stays accurate at any ell/dx, unlike the direct solve
            ! of K w = k*, which for GP_maxRadius = 3 already loses 6 digits at
            ! ell/dx = 96 in quadruple precision
            allocate(predVect(ns, np), targetCen(ndim, np), targetAvg(ndim, np))
            do i=1,np
                targetCen(:,i) = XXstr(:,i)/dl
            end do
            targetAvg = .false.
            predVect = GP_sqExpPredVect(averaged, cen, targetAvg, targetCen, dl, GP_ell)

            ! make 1-norm of each individual prediction vector equal to 1
            do i=1,np
                predVect(:,i) = predVect(:,i)/SUM(predVect(:,i))
            end do

            ! convert from quad precision to double precision
            GP_predictionVectors(1:ns, 1:nq, north, rr) = &
                REAL(predVect(:,(north-1)*nq+1:north*nq))

            GP_predictionVectors(1:ns, 1:nq, south, rr) = &
                REAL(predVect(:,(south-1)*nq+1:south*nq))

            GP_predictionVectors(1:ns, 1:nq, east, rr) = &
                REAL(predVect(:,(east-1)*nq+1:east*nq))

            GP_predictionVectors(1:ns, 1:nq, west, rr) = &
                REAL(predVect(:,(west-1)*nq+1:west*nq))

            GP_quadraturePoints(1:nq, rr) = REAL(quadraturePoints)

            deallocate(quadraturePoints)
            deallocate(cen, averaged, targetCen, targetAvg)
            deallocate(XXstr)
            deallocate(predVect)
        end do

        write(*,*) "--------------------------------------------------------------"
        write(*,*) "GP variables initialized"
        write(*,*) "=============================================================="

    end subroutine GP_init

    subroutine GP_finalize()
        implicit none
        deallocate(GP_predictionVectors)
        deallocate(GP_stencIdxs)
        deallocate(GP_quadraturePoints)
        deallocate(GP_quadratureWeights)
        deallocate(GP_nStenc)
        deallocate(GP_nQuadrature)
        deallocate(GP_nPred)
        write(*,*) "=============================================================="
        write(*,*) "GP variables deallocated."
        write(*,*) "=============================================================="
    end subroutine GP_finalize

    pure function GP_sqExpPredVect(avgData, cenData, avgTarget, cenTarget, dl, ell) result(w)
        ! function:     GP_sqExpPredVect
        ! purpose:      The prediction vectors of a GP with the separable squared
        !               exponential kernel, for a set of targets from the same data,
        !               where in each direction every datum and target is either a
        !               pointwise value or an average over one grid spacing (e.g. a
        !               Riemann flux is a point value across its face and an average
        !               along it, and a cell average is an average in both directions).
        !
        !               The direct solve K^{-1}k* gets hopelessly ill-conditioned as
        !               ell/dl grows, which a convergence study with ell held fixed
        !               runs into. Instead the kernel is expanded as
        !                 exp(-(x-y)^2/(2 ell^2)) = sum_n phi_n(x) phi_n(y),
        !                 phi_n(x) = exp(-x^2/(2 ell^2)) (x/ell)^n / sqrt(n!),
        !               so K = Phi Phi^T and k* = Phi phi*, where Phi holds the data
        !               applied to the basis functions (products of the two directions in
        !               2D). The prediction vector w = K^{-1}k* then minimizes
        !               ||Phi^T w - phi*||. With x = dl*xi, phi_n = (dl/ell)^n phit_n(xi)
        !               with phit_n of order 1, so this is a least squares problem whose
        !               rows are weighted by powers of dl/ell. Householder QR with the
        !               rows sorted by size solves it accurately at any ell/dl, and
        !               without forming K. The sum is truncated once (4 dl/ell)^n/sqrt(n!)
        !               falls below 1e-40, which covers data and targets within 3.5 grid
        !               spacings of the origin. All targets share one QR factorization.
        !
        ! Inputs:       - avgData (logical) avgData(d,a) is true if datum a is an
        !                 average over [c-dl/2, c+dl/2] in direction d, false if it is a
        !                 point value at c
        !               - cenData (quadruple precision real) cenData(d,a) is that c, in
        !                 units of dl(d)
        !               - avgTarget, cenTarget the same for each target, (d,t)
        !               - dl (quadruple precision real) the grid spacing in each direction
        !               - ell (quadruple precision real) the length scale of the kernel
        !
        ! Outputs:      - w (quadruple precision real) w(:,t) is the prediction vector
        !                 of target t, not normalized
        ! ------------------------------------------------------------
        implicit none
        logical, intent(in) :: avgData(:,:), avgTarget(:,:)
        real(qp), intent(in) :: cenData(:,:), cenTarget(:,:), dl(ndim), ell
        real(qp) :: w(SIZE(avgData,2), SIZE(avgTarget,2))
        ! local variables
        real(qp), allocatable :: fData(:,:,:), fTarget(:,:,:), Amat(:,:), bmat(:,:)
        real(qp) :: eps(ndim), scale, sqrtFact
        integer :: nmax, nData, nTarget, nRows, id, d, n, m, deg, row

        nData = SIZE(avgData,2)
        nTarget = SIZE(avgTarget,2)
        eps = dl/ell
        nmax = 12
        sqrtFact = 1.0_qp
        do n=1,200
            sqrtFact = sqrtFact*SQRT(REAL(n, qp))
            if (n >= nmax .and. (4.0_qp*MAXVAL(eps))**n/sqrtFact < 1.0e-40_qp) exit
        end do
        nmax = MAX(nmax, n)

        ! each datum and target applied to the basis functions in each direction
        allocate(fData(0:nmax, ndim, nData), fTarget(0:nmax, ndim, nTarget))
        do id=1,nData
            do d=1,ndim
                fData(:,d,id) = basis(avgData(d,id), cenData(d,id), eps(d))
            end do
        end do
        do id=1,nTarget
            do d=1,ndim
                fTarget(:,d,id) = basis(avgTarget(d,id), cenTarget(d,id), eps(d))
            end do
        end do

        ! one row per pair (n, m) with n + m <= nmax, in order of total degree
        nRows = (nmax+1)*(nmax+2)/2
        allocate(Amat(nRows, nData), bmat(nRows, nTarget))
        row = 0
        do deg=0,nmax
            do n=deg,0,-1
                m = deg - n
                row = row + 1
                scale = eps(xdir)**n*eps(ydir)**m
                Amat(row,:) = scale*fData(n,xdir,:)*fData(m,ydir,:)
                bmat(row,:) = scale*fTarget(n,xdir,:)*fTarget(m,ydir,:)
            end do
        end do

        w = linAlgQuadPrecision_leastSquares(Amat, bmat)

    contains

        pure function basis(avg, c, e) result(f)
            ! phit_n = exp(-e^2 xi^2/2) xi^n/sqrt(n!), n = 0,...,nmax, at the point xi = c
            ! or averaged over [c-1/2, c+1/2] (by the Taylor series of the Gaussian)
            logical, intent(in) :: avg
            real(qp), intent(in) :: c, e
            real(qp) :: f(0:nmax)
            ! local variables
            real(qp) :: term, total, sf, hi, lo, powHi, powLo
            integer :: nn, k, p

            hi = c + 0.5_qp
            lo = c - 0.5_qp
            sf = 1.0_qp
            do nn=0,nmax
                if (nn > 0) sf = sf*SQRT(REAL(nn, qp))
                if (.not. avg) then
                    f(nn) = EXP(-e**2*c**2/2.0_qp)*c**nn/sf
                else
                    ! sum_k (-e^2/2)^k/k! times the average of xi^(nn+2k) over the cell
                    total = 0.0_qp
                    term = 1.0_qp
                    powHi = hi**(nn+1)
                    powLo = lo**(nn+1)
                    do k=0,400
                        p = nn + 2*k
                        if (k > 0) then
                            term = term*(-e**2/2.0_qp)/k
                            powHi = powHi*hi**2
                            powLo = powLo*lo**2
                        end if
                        total = total + term*(powHi - powLo)/(p+1)
                        if (k > 2 .and. ABS(term)*MAX(ABS(powHi), ABS(powLo)) &
                            < 1.0e-40_qp*(ABS(total) + (ABS(c)+0.5_qp)**(nn+1))) exit
                    end do
                    f(nn) = total/sf
                end if
            end do

        end function basis

    end function GP_sqExpPredVect

end module GP
