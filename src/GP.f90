module GP

    use definitions, only: ndim, qp, qp_pi, max_string_length, xdir, ydir, north, south, east, west, nfaces
    use readParamFile, only: readParamFile_int, readParamFile_quadPrecisionReal
    use linAlgQuadPrecision, only: linAlgQuadPrecision_solveSPD, linAlgQuadPrecision_leastSquares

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
        real(qp), allocatable :: XX(:,:), XXstr(:,:), predVect(:,:), quadraturePoints(:)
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
            ! fill in GP training inputs
            allocate(XX(ndim, ns))
            allocate(XXstr(ndim, np))
            allocate(quadraturePoints(nq))
            XX(xdir, :) = GP_stencIdxs(xdir, 1:ns,rr)*dl(xdir)
            XX(ydir, :) = GP_stencIdxs(ydir, 1:ns,rr)*dl(ydir)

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

            allocate(predVect(ns, np))
            predVect = GP_volAvgToPointPredVect(XX, XXstr, ns, np, dl, GP_ell)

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
            deallocate(XX)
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

    pure function GP_volAvgToVolAvgSqExpKernel(p1, p2, dl, ell) result(kernel)
        ! function:     GP_volAvgToVolAvgSqExpKernel
        ! purpose:      Returns the covariance between volume averaged data located at p1=(x1,y1) and 
        !               volume averaged data located at p2=(x2,y2) where 
        !               we assume that pointwise data follows a Gaussian Process with a covariance function
        !               defined by the squared exponential (SE) kernel k(a,b). In other words, this
        !               function returns the integral of k(a,b) over both coordinates (a and b) where
        !               the integration in the first coordinate (the a-coordinate) of k is taken over the volume
        !               [x1-dx, x1+dx]x[y1-dy,y1+dy] and the integration in the second coordinate (the b-coordinate)
        !               of k is taken over the volume [x2-dx, x2+dx]x[y2-dy,y2+dy].
        !               
        !               See Reyes et al. 2018 "A New Class of High-Order Methods for Fluid Dynamics
        !               Simulations Using Gaussian Process Modeling: One-Dimensional Case" equation
        !               equation 22 or Bourgeois and Lee 2022 "GP-MOOD: A positivity-preserving high-order
        !               finite volume method for hyperbolic conservation laws" equations 9 and 12.
        ! 
        ! Inputs:       - p1(ndim) (quadruple precision real) spatial coordinate of the first data point, i.e.,
        !                 p1=(x1,y1)
        !               - p2(ndim) (quadruple precision real) spatial coordinate of the second data point, i.e.,
        !                 p2=(x2,y2)
        !               - dl(ndim) (quadruple precision real) grid spacing in x and y directions, i.e.,
        !                 dl(1) = dx and dl(2) = dy
        !               - ell (quadruple precision real) 
        !               
        ! Outputs:      - kernel (quadruple precision real) the value of the integrated SE kernel
        !                 evaluated at (p1, p2).
        ! ------------------------------------------------------------

        implicit none
        
        real(qp), intent(in), dimension(ndim) :: p1, p2, dl
        real(qp), intent(in) :: ell

        ! local variables
        real(qp) :: sep
        real(qp) :: kernel
        real(qp) :: sqrt2_ell, two_ell_sq, sqrt_pi_ell_sq
        real(qp) :: r1, r2, r3, r4, r5, r6
        integer :: i
        real(qp), parameter :: sqrt_two = SQRT(2._qp)

        sqrt2_ell = sqrt_two*ell
        two_ell_sq = 2._qp*ell**2
        sqrt_pi_ell_sq = SQRT(qp_pi)*ell**2

        kernel = 1._qp
        do i=1,ndim
            sep = p1(i)-p2(i) ! numerator of equation 13 in Bourgeois and Lee
            r1 = (sep+dl(i))/sqrt2_ell
            r2 = (sep-dl(i))/sqrt2_ell
            r3 = - (sep+dl(i))**2 / two_ell_sq
            r4 = - (sep-dl(i))**2 / two_ell_sq
            r5 = sep/sqrt2_ell
            r6 = - sep**2 / two_ell_sq

            kernel = kernel*&
                sqrt_pi_ell_sq/dl(i)**2 * &
                (&
                r1*ERF(r1) + r2*ERF(r2) &
                + (EXP(r3) + EXP(r4))/SQRT(qp_pi) &
                - 2._qp*(r5*ERF(r5) + EXP(r6)/SQRT(qp_pi)) &
                )
        end do

    end function GP_volAvgToVolAvgSqExpKernel

    pure function GP_volAvgToPointSqExpKernel(p1, p2, dl, ell) result(kernel)
        ! function:     GP_volAvgToPointSqExpKernel
        ! purpose:      Returns the covariance between volume averaged data located at p1=(x1,y1) and 
        !               pointwise data located at p2=(x2,y2) where 
        !               we assume that pointwise data follows a Gaussian Process with a covariance function
        !               defined by the squared exponential (SE) kernel k(a,b). In other words, this
        !               function returns the integral of k(a,p2) with respect to a
        !               over the volume [x1-dx, x1+dx]x[y1-dy,y1+dy].
        !               
        !               See Reyes et al. 2018 "A New Class of High-Order Methods for Fluid Dynamics
        !               Simulations Using Gaussian Process Modeling: One-Dimensional Case" equation
        !               equation 23 or Bourgeois and Lee 2022 "GP-MOOD: A positivity-preserving high-order
        !               finite volume method for hyperbolic conservation laws" equations 10 and 11.
        ! 
        ! Inputs:       - p1(ndim) (quadruple precision real) spatial coordinate of the first data point, i.e.,
        !                 p1=(x1,y1)
        !               - p2(ndim) (quadruple precision real) spatial coordinate of the second data point, i.e.,
        !                 p2=(x2,y2)
        !               - dl(ndim) (quadruple precision real) grid spacing in x and y directions, i.e.,
        !                 dl(1) = dx and dl(2) = dy
        !               - ell (quadruple precision real) 
        !               
        ! Outputs:      - kernel (quadruple precision real) the value of the integrated SE kernel
        !                 evaluated at (p1, p2).
        ! -----------------------------------------------------------

        implicit none
        
        real(qp), intent(in), dimension(ndim) :: p1, p2, dl
        real(qp), intent(in) :: ell

        ! local variables
        real(qp) :: sep
        real(qp) :: kernel
        real(qp) :: sqrt2_ell, half_delta
       real(qp) :: r1, r2
        integer :: i
        real(qp), parameter :: sqrt_two     = SQRT(2._qp)
        real(qp), parameter :: sqrt_half_pi = SQRT(qp_pi/2._qp)


        sqrt2_ell = sqrt_two*ell

        kernel = 1._qp
        do i=1,ndim
            half_delta = dl(i)/2._qp
            sep = p1(i)-p2(i) ! numerator of equation 13 in Bourgeois and Lee
            r1 = (sep+half_delta)/sqrt2_ell
            r2 = (sep-half_delta)/sqrt2_ell
            kernel = kernel*&
                sqrt_half_pi * (ell/dl(i)) * (ERF(r1) - ERF(r2))
        end do

    end function GP_volAvgToPointSqExpKernel

    pure function GP_volAvgToPointPredVect(XX, XXstr, nStenc, nPred, dl, ell) result(predVect)
        ! function:     GP_volAvgToPointPredVect
        ! purpose:      Construct the Gaussian process prediction vector(s) for predicting 
        !               pointwise data given volume averaged data.
        !               
        ! Inputs:       - XX(ndim, nStenc) (quadruple precision real) the cell
        !                 center coordinates of all of the cells in the GP stencil
        !               - XXstr(ndim, nPred) (quadruple precision real) the coordinates of the points
        !                 at which we want to predict pointwise data
        !               - nStenc (integer) the number of cells in the GP stencil
        !               - nPred (integer) the number of points at which we want to predict pointwise data
        !               - dl(ndim) (quadruple precision real) the grid spacing. dl(1) = dx, dl(2) = dy
        !               - ell is the hyperparameter of the squared exponential kernel
        !               
        ! Outputs:      - predVect(nStenc, nPred) the GP prediction vector(s).
        !                 The ith column of predVect is the prediction vector for
        !                 the ith point at which we want to predict pointwise data.
        ! ------------------------------------------------------------

        implicit none
        integer, intent(in) :: nStenc, nPred
        real(qp), intent(in), dimension(ndim, nStenc) :: XX
        real(qp), intent(in), dimension(ndim, nPred) :: XXstr
        real(qp), intent(in) :: dl(ndim), ell
        real(qp) :: predVect(nStenc, nPred)

        ! local variables
        integer :: i, j
        real(qp) :: Kcov(nStenc, nStenc), Kstr(nStenc, nPred)

        do i=1,nStenc
            do j=1,nStenc
                Kcov(i,j) = GP_volAvgToVolAvgSqExpKernel(XX(:,i), XX(:,j), dl, ell)
            end do
        end do

        do i=1,nStenc
            do j=1,nPred
                Kstr(i,j) = GP_volAvgToPointSqExpKernel(XX(:,i), XXstr(:,j), dl, ell)
            end do
        end do

        predVect = linAlgQuadPrecision_solveSPD(Kcov, Kstr)

    end function GP_volAvgToPointPredVect

    pure function GP_sqExpPredVect(avgData, cenData, avgTarget, cenTarget, dl, ell) result(w)
        ! function:     GP_sqExpPredVect
        ! purpose:      The prediction vector of a GP with the separable squared
        !               exponential kernel, for a target from data where, in each
        !               direction, every datum and the target is either a pointwise
        !               value or an average over one grid spacing (e.g. a Riemann flux
        !               is a point value across its face and an average along it).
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
        !               falls below 1e-40, which covers data within 3.5 grid spacings
        !               of the origin.
        !
        ! Inputs:       - avgData (logical) avgData(d,a) is true if datum a is an
        !                 average over [c-dl/2, c+dl/2] in direction d, false if it is a
        !                 point value at c
        !               - cenData (quadruple precision real) cenData(d,a) is that c, in
        !                 units of dl(d)
        !               - avgTarget, cenTarget the same for the target
        !               - dl (quadruple precision real) the grid spacing in each direction
        !               - ell (quadruple precision real) the length scale of the kernel
        !
        ! Outputs:      - w (quadruple precision real) the prediction vector, not
        !                 normalized
        ! ------------------------------------------------------------
        implicit none
        logical, intent(in) :: avgData(:,:), avgTarget(ndim)
        real(qp), intent(in) :: cenData(:,:), cenTarget(ndim), dl(ndim), ell
        real(qp) :: w(SIZE(avgData,2))
        ! local variables
        real(qp), allocatable :: fData(:,:,:), fTarget(:,:), Amat(:,:), bvec(:)
        real(qp) :: eps(ndim), scale, sqrtFact
        integer :: nmax, nData, nRows, id, d, n, m, deg, row

        nData = SIZE(avgData,2)
        eps = dl/ell
        nmax = 12
        sqrtFact = 1.0_qp
        do n=1,200
            sqrtFact = sqrtFact*SQRT(REAL(n, qp))
            if (n >= nmax .and. (4.0_qp*MAXVAL(eps))**n/sqrtFact < 1.0e-40_qp) exit
        end do
        nmax = MAX(nmax, n)

        ! each datum and the target applied to the basis functions in each direction
        allocate(fData(0:nmax, ndim, nData), fTarget(0:nmax, ndim))
        do id=1,nData
            do d=1,ndim
                fData(:,d,id) = basis(avgData(d,id), cenData(d,id), eps(d))
            end do
        end do
        do d=1,ndim
            fTarget(:,d) = basis(avgTarget(d), cenTarget(d), eps(d))
        end do

        ! one row per pair (n, m) with n + m <= nmax, in order of total degree
        nRows = (nmax+1)*(nmax+2)/2
        allocate(Amat(nRows, nData), bvec(nRows))
        row = 0
        do deg=0,nmax
            do n=deg,0,-1
                m = deg - n
                row = row + 1
                scale = eps(xdir)**n*eps(ydir)**m
                Amat(row,:) = scale*fData(n,xdir,:)*fData(m,ydir,:)
                bvec(row) = scale*fTarget(n,xdir)*fTarget(m,ydir)
            end do
        end do

        w = linAlgQuadPrecision_leastSquares(Amat, bvec)

    contains

        pure function basis(avg, c, e) result(f)
            ! phit_n = exp(-e^2 xi^2/2) xi^n/sqrt(n!), n = 0,...,nmax, at the point xi = c
            ! or averaged over [c-1/2, c+1/2] (by the Taylor series of the Gaussian)
            logical, intent(in) :: avg
            real(qp), intent(in) :: c, e
            real(qp) :: f(0:nmax)
            ! local variables
            real(qp) :: term, total, sf
            integer :: nn, k, p

            sf = 1.0_qp
            do nn=0,nmax
                if (nn > 0) sf = sf*SQRT(REAL(nn, qp))
                if (.not. avg) then
                    f(nn) = EXP(-e**2*c**2/2.0_qp)*c**nn/sf
                else
                    total = 0.0_qp
                    term = 1.0_qp
                    do k=0,400
                        p = nn + 2*k
                        if (k > 0) term = term*(-e**2/2.0_qp)/k
                        total = total + term*((c+0.5_qp)**(p+1) - (c-0.5_qp)**(p+1))/(p+1)
                        if (k > 2 .and. ABS(term)*(ABS(c)+0.5_qp)**(p+1) &
                            < 1.0e-40_qp*(ABS(total) + (ABS(c)+0.5_qp)**(nn+1))) exit
                    end do
                    f(nn) = total/sf
                end if
            end do

        end function basis

    end function GP_sqExpPredVect

end module GP
