module GP

    use definitions, only: ndim, qp, qp_pi, max_string_length, xdir, ydir, north, south, east, west, nfaces
    use readParamFile, only: readParamFile_int, readParamFile_quadPrecisionReal, readParamFile_isPresent
    use linAlgQuadPrecision, only: linAlgQuadPrecision_solveSPD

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
    public :: GP_faceToCellWeights
    public :: GP_faceAvgToCornerWeights

    ! public routines
    public :: GP_init
    public :: GP_finalize

    ! Gaussian Process Global variables
    integer :: GP_maxRadius
    integer:: GP_nStencMax, GP_nPredMax, GP_nQuadratureMax
    integer, allocatable, dimension(:) :: GP_nStenc, GP_nPred, GP_nQuadrature
    integer, allocatable :: GP_stencIdxs(:,:,:)
    real, allocatable :: GP_predictionVectors(:,:,:,:)
    real, allocatable, dimension(:,:) :: GP_quadraturePoints, GP_quadratureWeights

    ! Weights that map the values of a quantity at the 4 faces at x_{i-3/2},
    ! x_{i-1/2}, x_{i+1/2}, and x_{i+3/2} to its average over cell i, for each
    ! direction (the same weights apply to the y faces of cell j). Used by
    ! the 4th order FLICDdivB to build cell averages of the electric field
    ! from the Riemann fluxes. The 4th order flux-CT scheme uses the same
    ! weights to average the electric field at 4 cell corners along a face
    ! over that face.
    ! (face, direction)
    real :: GP_faceToCellWeights(4, ndim)

    ! Weights that map the averages of a quantity over 4 adjacent intervals one
    ! grid spacing wide, two on either side of a point, to its value at that
    ! point. Used by the 4th order flux-CT scheme to get the electric field at
    ! a cell corner from the Riemann fluxes on the 4 nearest faces along a line
    ! of faces through that corner.
    ! (face, direction)
    real :: GP_faceAvgToCornerWeights(4, ndim)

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
        real(qp) :: ell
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
        ! Length scale of the squared exponential kernel. If GP_ell is present
        ! and positive it sets ell directly, in the same units as the domain.
        ! Otherwise ell is GP_ellOverDelta times the smallest grid spacing.
        ! With ell/delta held fixed the prediction vectors are identical on
        ! every grid and don't reproduce linear data exactly. This leaves an
        ! O(delta) error in the scheme that eventually stops the convergence
        ! rate from reaching 2*GP_maxRadius+1. That error is proportional to
        ! (delta/ell)^(2*GP_maxRadius), so holding ell fixed as the grid is
        ! refined makes it O(delta^(2*GP_maxRadius+1)).
        ell = -1.0_qp
        if (readParamFile_isPresent(paramfile, "GP_ell")) then
            ell = readParamFile_quadPrecisionReal(paramfile, "GP_ell")
        end if
        if (ell <= 0.0_qp) then
            ell = readParamFile_quadPrecisionReal(paramfile, "GP_ellOverDelta")*MINVAL(dl)
        end if
        print*, "ell: ", ell
        print*, "ell/min(dx,dy): ", ell/MINVAL(dl)

        ! face to cell average and face average to corner weights in each direction
        do i=1,ndim
            GP_faceToCellWeights(:,i) = REAL(GP_faceToCellPredVect(dl(i), ell))
            GP_faceAvgToCornerWeights(:,i) = REAL(GP_faceAvgToCornerPredVect(dl(i), ell))
        end do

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
            predVect = GP_volAvgToPointPredVect(XX, XXstr, ns, np, dl, ell)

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

    pure function GP_faceToCellPredVect(delta, ell) result(predVect)
        ! function:     GP_faceToCellPredVect
        ! purpose:      Construct the 1D Gaussian process prediction vector for
        !               the average of a quantity over a cell of width delta
        !               centered at 0, given its pointwise values at the faces
        !               at -3*delta/2, -delta/2, delta/2, and 3*delta/2.
        !               The data is pointwise in the direction normal to the
        !               faces only (e.g. Riemann fluxes, which are averages along
        !               the face), so the problem is one dimensional.
        !
        !               Like the reconstruction, the weights only reproduce
        !               the cell averages of quadratics up to an error that scales
        !               like (delta/ell)^2, so they are 4th order accurate when
        !               ell is held fixed and 2nd order when ell/delta is.
        !
        ! Inputs:       - delta (quadruple precision real) the width of the cell
        !               - ell (quadruple precision real) the length scale of the
        !                 squared exponential kernel
        !
        ! Outputs:      - predVect(4) (quadruple precision real) the weights of the
        !                 four face values, normalized to sum to 1
        ! ------------------------------------------------------------
        implicit none
        real(qp), intent(in) :: delta, ell
        real(qp) :: predVect(4)
        ! local variables
        real(qp) :: xf(4), Kcov(4,4), Kstr(4)
        integer :: i, j

        xf = [-1.5_qp, -0.5_qp, 0.5_qp, 1.5_qp]*delta

        do i=1,4
            ! covariance between the pointwise values at two faces
            do j=1,4
                Kcov(i,j) = EXP(-(xf(i)-xf(j))**2/(2._qp*ell**2))
            end do
            ! covariance between the cell average and the pointwise value at a face
            Kstr(i) = SQRT(qp_pi/2._qp)*(ell/delta) &
                *(ERF((xf(i)+delta/2._qp)/(SQRT(2._qp)*ell)) - ERF((xf(i)-delta/2._qp)/(SQRT(2._qp)*ell)))
        end do

        predVect = linAlgQuadPrecision_solveSPD(Kcov, Kstr)
        predVect = predVect/SUM(predVect)

    end function GP_faceToCellPredVect

    pure function GP_faceAvgToCornerPredVect(delta, ell) result(predVect)
        ! function:     GP_faceAvgToCornerPredVect
        ! purpose:      Construct the 1D Gaussian process prediction vector for
        !               the pointwise value of a quantity at 0 given its averages
        !               over the 4 intervals of width delta centered at
        !               -3*delta/2, -delta/2, delta/2, and 3*delta/2. These are the
        !               4 faces nearest a cell corner along a line of faces through
        !               it, and the data are Riemann fluxes, which are averages
        !               along the face, so the problem is one dimensional. This is
        !               the 1D version of the GP reconstruction of pointwise values
        !               from cell averages.
        !
        !               In the polynomial limit (ell -> infinity) the weights are
        !               (-1, 7, 7, -1)/12. Like GP_faceToCellPredVect they are 4th
        !               order accurate when ell is held fixed and 2nd order when
        !               ell/delta is.
        !
        ! Inputs:       - delta (quadruple precision real) the width of the faces
        !               - ell (quadruple precision real) the length scale of the
        !                 squared exponential kernel
        !
        ! Outputs:      - predVect(4) (quadruple precision real) the weights of the
        !                 four face averages, normalized to sum to 1
        ! ------------------------------------------------------------
        implicit none
        real(qp), intent(in) :: delta, ell
        real(qp) :: predVect(4)
        ! local variables
        real(qp) :: xf(4), Kcov(4,4), Kstr(4), sep, r1, r2, r5
        integer :: i, j

        xf = [-1.5_qp, -0.5_qp, 0.5_qp, 1.5_qp]*delta

        do i=1,4
            ! covariance between the averages over two faces (the 1D version of
            ! GP_volAvgToVolAvgSqExpKernel)
            do j=1,4
                sep = xf(i)-xf(j)
                r1 = (sep+delta)/(SQRT(2._qp)*ell)
                r2 = (sep-delta)/(SQRT(2._qp)*ell)
                r5 = sep/(SQRT(2._qp)*ell)
                Kcov(i,j) = SQRT(qp_pi)*ell**2/delta**2 * &
                    (r1*ERF(r1) + r2*ERF(r2) + (EXP(-r1**2) + EXP(-r2**2))/SQRT(qp_pi) &
                     - 2._qp*(r5*ERF(r5) + EXP(-r5**2)/SQRT(qp_pi)))
            end do
            ! covariance between the average over a face and the pointwise value at 0
            Kstr(i) = SQRT(qp_pi/2._qp)*(ell/delta) &
                *(ERF((xf(i)+delta/2._qp)/(SQRT(2._qp)*ell)) - ERF((xf(i)-delta/2._qp)/(SQRT(2._qp)*ell)))
        end do

        predVect = linAlgQuadPrecision_solveSPD(Kcov, Kstr)
        predVect = predVect/SUM(predVect)

    end function GP_faceAvgToCornerPredVect

end module GP
