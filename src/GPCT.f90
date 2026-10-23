module GPCT

    ! Gaussian process constrained transport (GPCT) of order 2, 4, 6, or 8
    ! (sim_GPCTorder), which keeps a corner centered divergence of the cell averaged
    ! magnetic field at round off.
    !
    ! The cell averages of Bx and By change exactly by differences of the averages
    ! of Ez over the faces of the cell,
    !   dBx/dt = -(<Ez>_{i,j+1/2} - <Ez>_{i,j-1/2})/dy,
    !   dBy/dt =  (<Ez>_{i+1/2,j} - <Ez>_{i-1/2,j})/dx,
    ! and the Riemann fluxes hold two separate estimates of these face averages:
    ! F^x(By) = -Ez on the x faces and F^y(Bx) = Ez on the y faces. Since they
    ! aren't the averages of one and the same Ez, the raw fluxes don't preserve any
    ! divergence. GPCT replaces them, in two steps, with the averages of a single Ez:
    !
    !   1. Corner EMF reconstruction. The pointwise value of Ez (the EMF) at every
    !      cell corner is predicted from the Riemann fluxes of Ez on nearby x and y
    !      faces with a 2D GP. Each datum is a point value across its face and the
    !      average of Ez along it. The faces used are those on 2*halfLines+1
    !      parallel lines of faces through and next to the corner, 2*halfRows faces
    !      along each line, for both orientations:
    !        order 2: halfLines=0, halfRows=1 (4 faces, Toth's flux-CT average)
    !        order 4: halfLines=1, halfRows=1 (12 faces)
    !        order 6: halfLines=1, halfRows=2 (24 faces)
    !        order 8: halfLines=2, halfRows=2 (40 faces)
    !   2. Face EMF averaging. The average of Ez over each face is predicted from
    !      the corner values at the order nearest corners on the line of the face
    !      with a 1D GP, which become the new fluxes of By on the x faces and of
    !      Bx on the y faces.
    !
    ! The weights of step 2 are the same on every face, so the update of B is a
    ! discrete curl of the corner values, and the corner divergence built from the
    ! same weights (GPCT_divB) is preserved to round off however the corner values
    ! were found. Step 1 is free: its stencil and weights could change from corner
    ! to corner without breaking that. Both steps are of the order of the method
    ! when ell is held fixed as the grid is refined, and the weights approach
    ! polynomial ones as ell/dx grows. At order 4 those are 1/3 on the two faces of
    ! each line through the corner and -1/24 on the four faces next to them on the
    ! neighboring lines in step 1, and (-1,13,13,-1)/24 in step 2. The weights come
    ! from GP_sqExpPredVect, which stays accurate at the large ell/dx that a
    ! convergence study with ell held fixed reaches.
    !
    ! Index conventions: fluxRaw(:,xdir,i,j) is on the x face at i-1/2, fluxRaw(:,ydir,i,j)
    ! is on the y face at j-1/2, and a corner value with indices (i,j) is at the corner
    ! (i-1/2,j-1/2).

    use definitions, only: ndim, xdir, ydir, qp, max_string_length, magx_var, magy_var
    use gridBlock, only: gridBlock_t
    use simulation, only: sim_GPCTorder, sim_BC
    use readParamFile, only: readParamFile_int, readParamFile_quadPrecisionReal
    use GP, only: GP_ell, GP_sqExpPredVect
    use boundaryConditions, only: boundaryConditions_applyBlk

    implicit none

    private

    public :: GPCT_init, GPCT_correctFluxes, GPCT_curl, GPCT_divB
    public :: GPCT_nGuard, GPCT_updateRadius

    ! corner EMF reconstruction stencil. The corner (i-1/2,j-1/2) uses the x faces
    ! fluxRaw(:,xdir,i+m,j+r) for (m,r) = xFaces(:,f) and the y faces
    ! fluxRaw(:,ydir,i+k,j+n) for (k,n) = yFaces(:,f), f = 1,...,nFaces
    integer :: nFaces
    integer, allocatable :: xFaces(:,:), yFaces(:,:)
    real, allocatable :: xFaceWeights(:), yFaceWeights(:)

    ! face EMF averaging weights. avgWeights(q,xdir) multiplies the corner at
    ! i+q-order/2 on a y face (i,j-1/2), and avgWeights(q,ydir) the corner at
    ! j+q-order/2 on an x face (i-1/2,j)
    real, allocatable :: avgWeights(:,:)

    ! guard cells needed by GPCT: the corner values are computed on every corner the
    ! face EMF averaging reaches, from fluxes up to max(halfLines,halfRows) faces
    ! further out
    integer :: GPCT_nGuard = 0

    ! a cell whose order MOOD lowers changes the Riemann fluxes on its faces, and
    ! through the two steps the updates of every cell up to GPCT_updateRadius away
    ! in each direction (see gridBlock_lowerOrder)
    integer :: GPCT_updateRadius = 0

contains

    subroutine GPCT_init(paramfile)
        ! purpose:      Build the stencils and GP weights of both steps for the order
        !               sim_GPCTorder, the number of guard cells they need, and the
        !               reach of a lowered cell in the MOOD loop. Must be called
        !               after GP_init, which sets GP_ell.
        !
        ! Inputs:       - paramfile (character) name of the parameter file, read for
        !                 the grid spacing
        !
        ! Outputs:      - the module variables of GPCT
        ! ------------------------------------------------------------
        implicit none
        character(len=max_string_length), intent(in) :: paramfile
        ! local variables
        real(qp) :: dl(ndim)
        ! the faces of step 1 are on 2*halfLines+1 lines, 2*halfRows faces along each
        integer :: halfLines, halfRows, m, r, f

        write(*,*) "=============================================================="
        write(*,*) "Initializing GPCT"
        write(*,*) "--------------------------------------------------------------"

        dl(xdir) = (readParamFile_quadPrecisionReal(paramfile, "grid_xEnd") &
                  - readParamFile_quadPrecisionReal(paramfile, "grid_xBeg")) &
                  /readParamFile_int(paramfile, "grid_Nx")
        dl(ydir) = (readParamFile_quadPrecisionReal(paramfile, "grid_yEnd") &
                  - readParamFile_quadPrecisionReal(paramfile, "grid_yBeg")) &
                  /readParamFile_int(paramfile, "grid_Ny")

        select case (sim_GPCTorder)
        case (2)
            halfLines = 0; halfRows = 1
        case (4)
            halfLines = 1; halfRows = 1
        case (6)
            halfLines = 1; halfRows = 2
        case (8)
            halfLines = 2; halfRows = 2
        case default
            error stop "GPCT_init: sim_GPCTorder must be 2, 4, 6, or 8"
        end select

        ! the y faces are the x faces rotated by 90 degrees
        nFaces = (2*halfLines+1)*(2*halfRows)
        allocate(xFaces(ndim, nFaces), yFaces(ndim, nFaces))
        allocate(xFaceWeights(nFaces), yFaceWeights(nFaces))
        f = 0
        do m=-halfLines,halfLines
            do r=-halfRows,halfRows-1
                f = f + 1
                xFaces(:,f) = [m, r]
                yFaces(:,f) = [r, m]
            end do
        end do
        call cornerWeights(dl, xFaceWeights, yFaceWeights)

        allocate(avgWeights(sim_GPCTorder, ndim))
        avgWeights(:,xdir) = REAL(faceAvgWeights(dl(xdir), sim_GPCTorder))
        avgWeights(:,ydir) = REAL(faceAvgWeights(dl(ydir), sim_GPCTorder))

        GPCT_nGuard = sim_GPCTorder/2 + MAX(halfLines, halfRows)
        GPCT_updateRadius = updateRadius()

        write(*,*) "GPCT order: ", sim_GPCTorder
        write(*,*) "faces per corner in the corner EMF reconstruction: ", 2*nFaces
        write(*,*) "x face weights (m, r, weight):"
        do f=1,nFaces
            write(*,'(2i4,es24.15)') xFaces(:,f), xFaceWeights(f)
        end do
        write(*,*) "face EMF averaging weights along x: ", avgWeights(:,xdir)
        write(*,*) "guard cells needed: ", GPCT_nGuard, ", MOOD update radius: ", GPCT_updateRadius
        write(*,*) "--------------------------------------------------------------"
        write(*,*) "GPCT initialized"
        write(*,*) "=============================================================="

    end subroutine GPCT_init

    subroutine cornerWeights(dl, wx, wy)
        ! purpose:      The GP weights of the corner EMF reconstruction: the
        !               prediction vector of the pointwise value at the corner (0,0)
        !               from the averages along the faces in xFaces and yFaces,
        !               normalized to sum to 1.
        !
        ! Inputs:       - dl (quadruple precision real) dx and dy
        !
        ! Outputs:      - wx, wy (real) weights of the x faces and the y faces
        ! ------------------------------------------------------------
        implicit none
        real(qp), intent(in) :: dl(ndim)
        real, intent(out) :: wx(nFaces), wy(nFaces)
        ! local variables
        ! center (in units of dx and dy) and whether the datum is averaged, in each direction
        real(qp) :: center(ndim, 2*nFaces), w(2*nFaces, 1)
        logical :: averaged(ndim, 2*nFaces)
        integer :: a

        ! an x face is a point in x and an average over dy in y, a y face the reverse
        do a=1,nFaces
            center(:, a) = [REAL(xFaces(1,a), qp), xFaces(2,a) + 0.5_qp]
            averaged(:, a) = [.false., .true.]
            center(:, nFaces+a) = [yFaces(1,a) + 0.5_qp, REAL(yFaces(2,a), qp)]
            averaged(:, nFaces+a) = [.true., .false.]
        end do

        w = GP_sqExpPredVect(averaged, center, RESHAPE([.false., .false.], [ndim, 1]), &
                             RESHAPE([0.0_qp, 0.0_qp], [ndim, 1]), dl, GP_ell)
        w = w/SUM(w)
        wx = REAL(w(1:nFaces, 1))
        wy = REAL(w(nFaces+1:2*nFaces, 1))

    end subroutine cornerWeights

    function faceAvgWeights(delta, n) result(w)
        ! purpose:      The GP weights of the face EMF averaging along one direction:
        !               the prediction vector of the average over the face between
        !               the corners at -delta/2 and delta/2 from the pointwise values
        !               at the n nearest corners on its line, at (q-n/2-1/2)*delta for
        !               q = 1,...,n, normalized to sum to 1.
        !
        ! Inputs:       - delta (quadruple precision real) the width of the face
        !               - n (integer) the number of corners, the order of GPCT
        !
        ! Outputs:      - w (quadruple precision real) the weights
        ! ------------------------------------------------------------
        implicit none
        real(qp), intent(in) :: delta
        integer, intent(in) :: n
        real(qp) :: w(n)
        ! local variables
        real(qp) :: center(ndim, n), wm(n, 1)
        logical :: averaged(ndim, n)
        integer :: q

        ! the corners are points on the line y = 0, the target is the average along it
        do q=1,n
            center(:, q) = [q - n/2 - 0.5_qp, 0.0_qp]
        end do
        averaged = .false.
        wm = GP_sqExpPredVect(averaged, center, RESHAPE([.true., .false.], [ndim, 1]), &
                              RESHAPE([0.0_qp, 0.0_qp], [ndim, 1]), [delta, delta], GP_ell)
        w = wm(:,1)/SUM(wm(:,1))

    end function faceAvgWeights

    function updateRadius() result(radius)
        ! purpose:      How far, in either direction, the update of a cell can change
        !               when the Riemann fluxes on the faces of the cell at (0,0)
        !               change: through the corner values that use those fluxes, the
        !               new fluxes that use those corners, and the cells that share
        !               those faces.
        implicit none
        integer :: radius
        ! local variables
        integer, parameter :: B = 40
        logical, dimension(-B:B, -B:B) :: rawX, rawY, corner, newX, newY
        integer :: i, j, f, q, h

        h = sim_GPCTorder/2
        rawX = .false.; rawY = .false.
        corner = .false.; newX = .false.; newY = .false.
        ! the faces of the cell (0,0): x faces at -1/2 and 1/2, y faces at -1/2 and 1/2
        rawX(0,0) = .true.; rawX(1,0) = .true.
        rawY(0,0) = .true.; rawY(0,1) = .true.

        do j=-B+3,B-3
            do i=-B+3,B-3
                do f=1,nFaces
                    if (rawX(i+xFaces(1,f), j+xFaces(2,f)) .or. rawY(i+yFaces(1,f), j+yFaces(2,f))) corner(i,j) = .true.
                end do
            end do
        end do
        do j=-B+5,B-5
            do i=-B+5,B-5
                do q=1,sim_GPCTorder
                    if (corner(i+q-h, j)) newY(i,j) = .true.
                    if (corner(i, j+q-h)) newX(i,j) = .true.
                end do
            end do
        end do
        radius = 0
        do j=-B+6,B-6
            do i=-B+6,B-6
                if (newX(i,j) .or. newX(i+1,j) .or. newY(i,j) .or. newY(i,j+1)) then
                    radius = MAX(radius, ABS(i), ABS(j))
                end if
            end do
        end do

    end function updateRadius

    subroutine fillFaceGuards(blk, E)
        ! purpose:      Fill the face data E outside of the faces whose Riemann fluxes
        !               getFluxes_ computes (indices strtIdx-1 to stopIdx+2 in each
        !               direction). With periodic boundaries every guard cell gets the
        !               value at its periodic image, the same as for the cell data.
        !               With outflow boundaries the value of the nearest computed face
        !               is copied out, since the cell data's copy of the boundary cell
        !               would overwrite the computed flux on the boundary face at
        !               stopIdx+1 (the x face at stopIdx+1/2).
        implicit none
        type(gridBlock_t), intent(in) :: blk
        real, contiguous, intent(in out) :: E(:, blk%minIdx(xdir):, blk%minIdx(ydir):)
        ! local variables
        integer :: i, j, lo(ndim), hi(ndim)

        if (sim_BC == 'periodic') then
            call boundaryConditions_applyBlk(blk, E)
            return
        end if

        lo = blk%strtIdx - 1
        hi = blk%stopIdx + 2
        do i=blk%minIdx(xdir), lo(xdir)-1
            E(:,i,:) = E(:,lo(xdir),:)
        end do
        do i=hi(xdir)+1, blk%maxIdx(xdir)
            E(:,i,:) = E(:,hi(xdir),:)
        end do
        do j=blk%minIdx(ydir), lo(ydir)-1
            E(:,:,j) = E(:,:,lo(ydir))
        end do
        do j=hi(ydir)+1, blk%maxIdx(ydir)
            E(:,:,j) = E(:,:,hi(ydir))
        end do

    end subroutine fillFaceGuards

    subroutine GPCT_correctFluxes(blk)
        ! purpose:      Replace the fluxes of By on the x faces and of Bx on the y
        !               faces of the interior cells with the averages of a single Ez
        !               (corner EMF reconstruction, then face EMF averaging), and set
        !               the fluxes of the normal components to zero. blk%fluxRaw isn't
        !               changed, so this can be redone from it on every pass of the
        !               MOOD loop.
        !
        ! Inputs:       - blk (gridBlock_t) with blk%fluxRaw filled
        !
        ! Outputs:      - blk%flux with the magnetic field components corrected
        ! ------------------------------------------------------------
        implicit none
        type(gridBlock_t), intent(in out) :: blk
        ! local variables
        ! Efaces(1,:,:) is Ez on the x faces and Efaces(2,:,:) is Ez on the y faces,
        ! Ez(1,:,:) is Ez at the corners. Leading dimensions so that
        ! boundaryConditions_applyBlk can fill them
        real, allocatable :: Efaces(:,:,:), Ez(:,:,:)
        real :: e
        integer :: i, j, f, q, h

        h = sim_GPCTorder/2

        allocate(Efaces(2, blk%minIdx(xdir):blk%maxIdx(xdir), &
                           blk%minIdx(ydir):blk%maxIdx(ydir)))
        allocate(Ez(1, blk%minIdx(xdir):blk%maxIdx(xdir), &
                       blk%minIdx(ydir):blk%maxIdx(ydir)))
        Efaces(1,:,:) = -blk%fluxRaw(magy_var,xdir,:,:)
        Efaces(2,:,:) =  blk%fluxRaw(magx_var,ydir,:,:)
        call fillFaceGuards(blk, Efaces)
        Ez = 0.0

        ! corner EMF reconstruction on every corner the face EMF averaging reaches,
        ! the corners strtIdx-h+1 to stopIdx+h in each direction
        !$omp parallel do collapse(2) default(none) shared(blk, Efaces, Ez, xFaces, yFaces, &
        !$omp xFaceWeights, yFaceWeights, nFaces, h) private(i, j, f, e)
        do j=blk%strtIdx(ydir)-h+1, blk%stopIdx(ydir)+h
            do i=blk%strtIdx(xdir)-h+1, blk%stopIdx(xdir)+h
                e = 0.0
                do f=1,nFaces
                    e = e + xFaceWeights(f)*Efaces(1, i+xFaces(1,f), j+xFaces(2,f)) &
                          + yFaceWeights(f)*Efaces(2, i+yFaces(1,f), j+yFaces(2,f))
                end do
                Ez(1,i,j) = e
            end do
        end do
        !$omp end parallel do

        ! face EMF averaging. The magy_var component of the flux on the x face at
        ! i-1/2 is minus the average of Ez over the face, from the corners at
        ! j-h+1/2, ..., j+h-1/2 on its line
        !$omp parallel do collapse(2) default(none) shared(blk, Ez, avgWeights, h) private(i, j, q, e)
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir) + 1
                e = 0.0
                do q=1,2*h
                    e = e + avgWeights(q,ydir)*Ez(1, i, j+q-h)
                end do
                blk%flux(magy_var,xdir,i,j) = -e
            end do
        end do
        !$omp end parallel do

        ! the magx_var component of the flux on the y face at j-1/2 is the average
        ! of Ez over the face, from the corners at i-h+1/2, ..., i+h-1/2 on its line
        !$omp parallel do collapse(2) default(none) shared(blk, Ez, avgWeights, h) private(i, j, q, e)
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir) + 1
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                e = 0.0
                do q=1,2*h
                    e = e + avgWeights(q,xdir)*Ez(1, i+q-h, j)
                end do
                blk%flux(magx_var,ydir,i,j) = e
            end do
        end do
        !$omp end parallel do

        ! The normal component of B must carry no flux of its own: Bx changes only
        ! through Ez on the y faces and By only through Ez on the x faces. The
        ! analytic flux is already zero, but some Riemann solvers (e.g. HLLC) add a
        ! dissipation to it that isn't part of the curl, so it is zeroed here.
        blk%flux(magx_var, xdir, :, :) = 0.0
        blk%flux(magy_var, ydir, :, :) = 0.0

    end subroutine GPCT_correctFluxes

    subroutine GPCT_curl(blk, Az, B)
        ! purpose:      The discrete curl of a vector potential Az zhat that GPCT
        !               takes, i.e. the same face EMF averaging and differences that
        !               update B. A B set this way has a GPCT_divB of zero to round off.
        !
        ! Inputs:       - blk (gridBlock_t) the block
        !               - Az (real array) Az(1,i,j) is the pointwise value of Az at
        !                 the corner (i-1/2,j-1/2), on every corner of the array
        !
        ! Outputs:      - B (real array) Bx and By, B(magx_var:magy_var,i,j), in the
        !                 interior cells, zero in the guard cells
        ! ------------------------------------------------------------
        implicit none
        type(gridBlock_t), intent(in) :: blk
        real, intent(in) :: Az(1, blk%minIdx(xdir):blk%maxIdx(xdir), &
                                  blk%minIdx(ydir):blk%maxIdx(ydir))
        real, intent(out) :: B(magx_var:magy_var, blk%minIdx(xdir):blk%maxIdx(xdir), &
                                                  blk%minIdx(ydir):blk%maxIdx(ydir))
        ! local variables
        integer :: i, j, q, h

        h = sim_GPCTorder/2
        B = 0.0
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                do q=1,2*h
                    B(magx_var,i,j) = B(magx_var,i,j) &
                        + avgWeights(q,xdir)*(Az(1,i+q-h,j+1) - Az(1,i+q-h,j))/blk%dl(ydir)
                    B(magy_var,i,j) = B(magy_var,i,j) &
                        - avgWeights(q,ydir)*(Az(1,i+1,j+q-h) - Az(1,i,j+q-h))/blk%dl(xdir)
                end do
            end do
        end do

    end subroutine GPCT_curl

    subroutine GPCT_divB(blk, V, divb)
        ! purpose:      The corner centered divergence that GPCT preserves to round
        !               off: at the corner (i-1/2,j-1/2), the differences of Bx across
        !               it averaged along y and the differences of By across it
        !               averaged along x, both with the face EMF averaging weights,
        !                 sum_q a_q(y) (Bx_{i,j+q-h-1} - Bx_{i-1,j+q-h-1})/dx
        !               + sum_q a_q(x) (By_{i+q-h-1,j} - By_{i+q-h-1,j-1})/dy
        !               with h = sim_GPCTorder/2. It approximates the divergence of B
        !               to the order of the method. Commuting the constant coefficient
        !               averages and differences shows that the update of B by
        !               GPCT_correctFluxes leaves it unchanged.
        !
        ! Inputs:       - blk (gridBlock_t) the block
        !               - V (real array) the primitive variables (the cell averages of
        !                 Bx and By are V(magx_var,:,:) and V(magy_var,:,:)) with their
        !                 guard cells filled
        !
        ! Outputs:      - divb (real array) the divergence at the lower left corner of
        !                 every interior cell
        ! ------------------------------------------------------------
        implicit none
        type(gridBlock_t), intent(in) :: blk
        real, intent(in) :: V(:, blk%minIdx(xdir):, blk%minIdx(ydir):)
        real, intent(out) :: divb(blk%strtIdx(xdir):blk%stopIdx(xdir), blk%strtIdx(ydir):blk%stopIdx(ydir))
        ! local variables
        integer :: i, j, q, h

        h = sim_GPCTorder/2
        divb = 0.0
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                do q=1,2*h
                    divb(i,j) = divb(i,j) &
                        + avgWeights(q,ydir)*(V(magx_var,i,j+q-h-1) - V(magx_var,i-1,j+q-h-1))/blk%dl(xdir) &
                        + avgWeights(q,xdir)*(V(magy_var,i+q-h-1,j) - V(magy_var,i+q-h-1,j-1))/blk%dl(ydir)
                end do
            end do
        end do

    end subroutine GPCT_divB

end module GPCT
