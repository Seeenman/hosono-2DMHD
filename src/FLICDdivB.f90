module FLICDdivB
    use definitions, only: ndim, xdir, ydir, nConsVars, nPrimVars, dens_var, velx_var, vely_var, &
                           pres_var, gamm_var, magx_var, magy_var, magz_var
    use gridBlock, only: gridBlock_t
    use simulation, only: sim_FLICDorder, sim_divBschemeID, sim_fluxCT, &
                          sim_hyperdiffusionStrength, sim_hyperdiffusionOrder
    use GP, only: GP_faceToCellWeights, GP_faceAvgToCornerWeights
    use boundaryConditions, only: boundaryConditions_applyBlk
    use convert, only: convert_cons2prim
    use eigen, only: eigen_c_fs

    implicit none

    private

    public :: FLICDdivB_fluxCorrections, FLICDdivB_hyperdiffusion, FLICDdivB_curl

contains

    subroutine FLICDdivB_fluxCorrections(blk)
        ! Flux-interpolated central difference scheme to
        ! maintain div(B)=0 from Tóth section 4.5, or the flux-interpolated
        ! constrained transport scheme from Tóth section 4.4 if
        ! sim_divBscheme is fluxct. Either one is replaced by a 4th order
        ! version of it if sim_FLICDorder is 4.

        implicit none
        type(gridBlock_t), intent(in out) :: blk

        ! raw flux holds the fluxes that the Riemann solver
        ! returns without any div(B)=0 control. rawFlux is used here
        ! to build the corrected components of the magnetic field
        ! by using the cell centered constrained transport scheme from
        ! Tóth's 2000 paper "the div(B)=0 constraint in Shock-Capturing MHD codes".
        ! This is necessary because otherwise this routine
        ! would overwrite blk%flux multiple times during the MOOD loop
        ! and we wouldn't have a consistent starting point to recompute the
        ! corrected values of the magnetic field from on each iteration
        ! of the mood loop.
        if (sim_divBschemeID == sim_fluxCT) then
            if (sim_FLICDorder == 4) then
                call fluxCorrectionsCT4(blk)
            else
                call fluxCorrectionsCT(blk)
            end if
        else
            if (sim_FLICDorder == 4) then
                call fluxCorrections4(blk)
            else
                call fluxCorrections2(blk)
            end if
        end if

        ! The normal component of B must carry no flux of its own. In the 2D FLICD
        ! scheme B_x is advanced solely by the y derivative of the z-component of the
        ! electric field (Ez) and B_y is advanced solely by the x derivative of Ez.
        ! So F^x(B_x) and F^y(B_y) have to vanish for the divergence terms to cancel.
        ! The analytic flux is already zero, but some Riemann solvers may (e.g. HLLC)
        ! add a dissipation that is not part of the cancellation.
        ! So we zero out those components here.
        blk%flux(magx_var, xdir, :, :) = 0.0
        blk%flux(magy_var, ydir, :, :) = 0.0

    end subroutine FLICDdivB_fluxCorrections

    subroutine fluxCorrections2(blk)
        ! The 2nd order flux-interpolated central difference scheme. It preserves
        ! the cell centered divergence
        !   (Bx_{i+1,j} - Bx_{i-1,j})/(2dx) + (By_{i,j+1} - By_{i,j-1})/(2dy)
        ! to round off.

        implicit none
        type(gridBlock_t), intent(in out) :: blk
        ! local variables
        integer :: i,j

        !$omp parallel do collapse(2) private(i,j)
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir) + 1
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir) + 1
                if (blk%recomputeFLICD(i,j)) then
                    ! correction for the magy_var component of the xdir flux
                    blk%flux(magy_var,xdir,i,j) = &
                        (2 * blk%fluxRaw(magy_var,xdir,i  ,j  ) &
                        + blk%fluxRaw(magy_var,xdir,i+1,j  ) &
                        + blk%fluxRaw(magy_var,xdir,i-1,j  ) &
                        - blk%fluxRaw(magx_var,ydir,i  ,j+1) &
                        - blk%fluxRaw(magx_var,ydir,i  ,j  ) &
                        - blk%fluxRaw(magx_var,ydir,i-1,j  ) &
                        - blk%fluxRaw(magx_var,ydir,i-1,j+1) )/8.0
                    ! correction for the magx_var component of the ydir flux
                    blk%flux(magx_var,ydir,i,j) = &
                        (2 * blk%fluxRaw(magx_var,ydir,i  ,j  ) &
                        + blk%fluxRaw(magx_var,ydir,i  ,j+1) &
                        + blk%fluxRaw(magx_var,ydir,i  ,j-1) &
                        - blk%fluxRaw(magy_var,xdir,i+1,j  ) &
                        - blk%fluxRaw(magy_var,xdir,i  ,j  ) &
                        - blk%fluxRaw(magy_var,xdir,i  ,j-1) &
                        - blk%fluxRaw(magy_var,xdir,i+1,j-1) )/8.0
                end if
            end do
        end do
        !$omp end parallel do

    end subroutine fluxCorrections2

    subroutine fluxCorrectionsCT(blk)
        ! The 2nd order flux-interpolated constrained transport scheme (flux-CT). Ez
        ! is estimated at each cell corner by averaging the raw fluxes on the 4
        ! faces that meet there, and the corrected fluxes make the update of B the
        ! curl of those corner values. It preserves the corner centered divergence
        !   (Bx_{i,j} + Bx_{i,j-1} - Bx_{i-1,j} - Bx_{i-1,j-1})/(2dx)
        ! + (By_{i,j} + By_{i-1,j} - By_{i,j-1} - By_{i-1,j-1})/(2dy)
        ! at the corner (i-1/2,j-1/2) to round off.
        !
        ! The corrected fluxes only differ from flux-CD's (fluxCorrections2) in
        ! which neighbors of a face's own raw flux get averaged in: flux-CD
        ! averages along the face normal, flux-CT along the face. Unlike flux-CD,
        ! every pattern of the normal component of B that alternates every cell
        ! along the normal is seen by the preserved divergence, so it can't be
        ! built up by the scheme (e.g. By alternating in y).
        !
        ! The corrected flux on a face reaches the same raw fluxes as flux-CD's,
        ! so the MOOD loop flags the same radius of cells (see gridBlock_lowerOrder).

        implicit none
        type(gridBlock_t), intent(in out) :: blk
        ! local variables
        integer :: i,j

        !$omp parallel do collapse(2) private(i,j)
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir) + 1
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir) + 1
                if (blk%recomputeFLICD(i,j)) then
                    ! correction for the magy_var component of the xdir flux,
                    ! -(Ez(i-1/2,j-1/2) + Ez(i-1/2,j+1/2))/2
                    blk%flux(magy_var,xdir,i,j) = &
                        (2 * blk%fluxRaw(magy_var,xdir,i  ,j  ) &
                        + blk%fluxRaw(magy_var,xdir,i  ,j+1) &
                        + blk%fluxRaw(magy_var,xdir,i  ,j-1) &
                        - blk%fluxRaw(magx_var,ydir,i  ,j+1) &
                        - blk%fluxRaw(magx_var,ydir,i  ,j  ) &
                        - blk%fluxRaw(magx_var,ydir,i-1,j  ) &
                        - blk%fluxRaw(magx_var,ydir,i-1,j+1) )/8.0
                    ! correction for the magx_var component of the ydir flux,
                    ! (Ez(i-1/2,j-1/2) + Ez(i+1/2,j-1/2))/2
                    blk%flux(magx_var,ydir,i,j) = &
                        (2 * blk%fluxRaw(magx_var,ydir,i  ,j  ) &
                        + blk%fluxRaw(magx_var,ydir,i+1,j  ) &
                        + blk%fluxRaw(magx_var,ydir,i-1,j  ) &
                        - blk%fluxRaw(magy_var,xdir,i+1,j  ) &
                        - blk%fluxRaw(magy_var,xdir,i  ,j  ) &
                        - blk%fluxRaw(magy_var,xdir,i  ,j-1) &
                        - blk%fluxRaw(magy_var,xdir,i+1,j-1) )/8.0
                end if
            end do
        end do
        !$omp end parallel do

    end subroutine fluxCorrectionsCT

    subroutine fluxCorrections4(blk)
        ! 4th order version of the flux-interpolated central difference scheme.
        !
        ! The 2nd order scheme estimates Ez at cell centers by averaging the raw
        ! fluxes on the 4 faces of each cell, and its corrected fluxes make the
        ! update of B a 3 point central difference of that estimate. Both steps
        ! are 2nd order accurate. Here instead
        !   1. the cell average of Ez is built from the 4 nearest faces in each
        !      direction with GP_faceToCellWeights, and the x and y estimates
        !      are averaged, and
        !   2. the corrected fluxes are chosen so that the update of B is the
        !      5 point, 4th order central difference of those cell averages,
        !        dBy/dt = D4x(Ez),  dBx/dt = -D4y(Ez),  where
        !        D4x(f)_i = (-f_{i+2} + 8 f_{i+1} - 8 f_{i-1} + f_{i-2})/(12 dx).
        ! D4x and D4y commute, so the divergence
        !   D4x(Bx) + D4y(By)
        ! is preserved to round off, the same way the cell centered divergence
        ! is for the 2nd order scheme.
        !
        ! The raw fluxes hold Ez through fluxRaw(magy_var,xdir) = -Ez on
        ! x faces and fluxRaw(magx_var,ydir) = Ez on y faces.
        !
        ! Ez is only computed in the interior. Its guard cells, which D4 reaches
        ! 2 cells into, are filled with the boundary conditions.
        !
        ! Unlike the 2nd order scheme, every corrected flux is recomputed on each
        ! pass of the MOOD loop since it's cheap. blk%recomputeFLICD still decides
        ! which cell updates are recomputed, and it is flagged far enough out
        ! from each lowered cell (see gridBlock_lowerOrder) to cover every
        ! corrected flux that changed.

        implicit none
        type(gridBlock_t), intent(in out) :: blk
        ! local variables
        ! leading dimension of 1 so that boundaryConditions_applyBlk can fill it
        ! (1, xcoordinate, ycoordinate)
        real, allocatable :: Ez(:,:,:)
        real :: wx(4), wy(4)
        integer :: i,j

        allocate(Ez(1, blk%minIdx(xdir):blk%maxIdx(xdir), &
                       blk%minIdx(ydir):blk%maxIdx(ydir)))
        Ez = 0.0
        wx = GP_faceToCellWeights(:, xdir)
        wy = GP_faceToCellWeights(:, ydir)

        ! cell averages of Ez. fluxRaw(:,xdir,i,j) is the flux on the x face at
        ! i-1/2, so the 4 nearest x faces of cell i are at indices i-1,...,i+2
        !$omp parallel do collapse(2) default(none) shared(blk, Ez, wx, wy) private(i,j)
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                Ez(1,i,j) = 0.5*( &
                    - (wx(1)*blk%fluxRaw(magy_var,xdir,i-1,j) + wx(2)*blk%fluxRaw(magy_var,xdir,i  ,j) &
                     + wx(3)*blk%fluxRaw(magy_var,xdir,i+1,j) + wx(4)*blk%fluxRaw(magy_var,xdir,i+2,j)) &
                    + (wy(1)*blk%fluxRaw(magx_var,ydir,i,j-1) + wy(2)*blk%fluxRaw(magx_var,ydir,i,j  ) &
                     + wy(3)*blk%fluxRaw(magx_var,ydir,i,j+1) + wy(4)*blk%fluxRaw(magx_var,ydir,i,j+2)))
            end do
        end do
        !$omp end parallel do

        call boundaryConditions_applyBlk(blk, Ez)

        ! magy_var component of the flux on the x face at i-1/2
        !$omp parallel do collapse(2) default(none) shared(blk, Ez) private(i,j)
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir) + 1
                blk%flux(magy_var,xdir,i,j) = &
                    -(-Ez(1,i-2,j) + 7*Ez(1,i-1,j) + 7*Ez(1,i,j) - Ez(1,i+1,j))/12.0
            end do
        end do
        !$omp end parallel do

        ! magx_var component of the flux on the y face at j-1/2
        !$omp parallel do collapse(2) default(none) shared(blk, Ez) private(i,j)
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir) + 1
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                blk%flux(magx_var,ydir,i,j) = &
                    (-Ez(1,i,j-2) + 7*Ez(1,i,j-1) + 7*Ez(1,i,j) - Ez(1,i,j+1))/12.0
            end do
        end do
        !$omp end parallel do

    end subroutine fluxCorrections4

    subroutine fluxCorrectionsCT4(blk)
        ! 4th order version of the flux-interpolated constrained transport scheme.
        !
        ! The cell averages of B change exactly by the difference of the averages
        ! of Ez over the faces of the cell,
        !   dBx/dt = -(<Ez>_{i,j+1/2} - <Ez>_{i,j-1/2})/dy,
        !   dBy/dt =  (<Ez>_{i+1/2,j} - <Ez>_{i-1/2,j})/dx,
        ! where <Ez>_{i,j-1/2} is the average of Ez along the y face at j-1/2. The raw
        ! fluxes on the x faces and on the y faces are two separate estimates of these
        ! face averages, which is why they preserve no divergence. Here both come from
        ! a single set of pointwise values of Ez at the cell corners:
        !   1. at each corner, the raw fluxes on the 4 nearest faces along each of the
        !      two lines of faces through it are interpolated to the corner with
        !      GP_faceAvgToCornerWeights (polynomial limit (-1, 7, 7, -1)/12), and the
        !      estimates from the x faces and the y faces are averaged, then
        !   2. the average of Ez over each face comes from the 4 nearest corners along
        !      the face with GP_faceToCellWeights (polynomial limit (-1, 13, 13, -1)/24).
        ! Both steps are 4th order and the differences in the update are exact for
        ! cell averages, so the scheme is 4th order. With 2 point averages in both steps
        ! it is the 2nd order flux-CT scheme (fluxCorrectionsCT).
        !
        ! Writing a(x) and a(y) for GP_faceToCellWeights, it preserves the divergence
        ! at the corner (i-1/2,j-1/2)
        !     sum_k a_k(y) (Bx_{i,j+k-3} - Bx_{i-1,j+k-3})/dx
        !   + sum_k a_k(x) (By_{i+k-3,j} - By_{i+k-3,j-1})/dy
        ! to round off, a 4th order accurate divergence of cell averages, since the
        ! constant coefficient averages and differences commute.
        !
        ! Index conventions: fluxRaw(:,xdir,i,j) is on the x face at i-1/2 and holds
        ! F^x(By) = -Ez there, fluxRaw(:,ydir,i,j) is on the y face at j-1/2 and holds
        ! F^y(Bx) = Ez there, and Ez(1,i,j) is at the corner (i-1/2,j-1/2).
        !
        ! Step 1 reaches raw fluxes 2 faces beyond the interior, one more than are
        ! computed, so like fluxCorrections4 the corner values are only computed in the
        ! interior and they and the raw fluxes get their guard cells from the boundary
        ! conditions.
        !
        ! Every corrected flux is recomputed on each pass of the MOOD loop. The update of
        ! a cell changes when a cell up to 4 away in the taxicab metric is lowered, the
        ! same as for fluxCorrections4 (see gridBlock_lowerOrder).

        implicit none
        type(gridBlock_t), intent(in out) :: blk
        ! local variables
        ! leading dimensions so that boundaryConditions_applyBlk can fill them
        ! Efaces(1,:,:) is Ez on the x faces and Efaces(2,:,:) is Ez on the y faces
        real, allocatable :: Ez(:,:,:), Efaces(:,:,:)
        real :: wx(4), wy(4), ax(4), ay(4)
        integer :: i,j

        allocate(Ez(1, blk%minIdx(xdir):blk%maxIdx(xdir), &
                       blk%minIdx(ydir):blk%maxIdx(ydir)))
        allocate(Efaces(2, blk%minIdx(xdir):blk%maxIdx(xdir), &
                           blk%minIdx(ydir):blk%maxIdx(ydir)))
        Ez = 0.0
        Efaces(1,:,:) = -blk%fluxRaw(magy_var,xdir,:,:)
        Efaces(2,:,:) =  blk%fluxRaw(magx_var,ydir,:,:)
        call boundaryConditions_applyBlk(blk, Efaces)

        wx = GP_faceAvgToCornerWeights(:, xdir)
        wy = GP_faceAvgToCornerWeights(:, ydir)
        ax = GP_faceToCellWeights(:, xdir)
        ay = GP_faceToCellWeights(:, ydir)

        ! pointwise Ez at the corner (i-1/2,j-1/2), from the x faces at i-1/2 above
        ! and below it and from the y faces at j-1/2 to its left and right
        !$omp parallel do collapse(2) default(none) shared(blk, Ez, Efaces, wx, wy) private(i,j)
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                Ez(1,i,j) = 0.5*( &
                      wy(1)*Efaces(1,i,j-2) + wy(2)*Efaces(1,i,j-1) &
                    + wy(3)*Efaces(1,i,j  ) + wy(4)*Efaces(1,i,j+1) &
                    + wx(1)*Efaces(2,i-2,j) + wx(2)*Efaces(2,i-1,j) &
                    + wx(3)*Efaces(2,i  ,j) + wx(4)*Efaces(2,i+1,j))
            end do
        end do
        !$omp end parallel do

        call boundaryConditions_applyBlk(blk, Ez)

        ! magy_var component of the flux on the x face at i-1/2: minus the average
        ! of Ez over the face, from the corners at j-3/2, j-1/2, j+1/2, and j+3/2
        !$omp parallel do collapse(2) default(none) shared(blk, Ez, ay) private(i,j)
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir) + 1
                blk%flux(magy_var,xdir,i,j) = &
                    -(ay(1)*Ez(1,i,j-1) + ay(2)*Ez(1,i,j) + ay(3)*Ez(1,i,j+1) + ay(4)*Ez(1,i,j+2))
            end do
        end do
        !$omp end parallel do

        ! magx_var component of the flux on the y face at j-1/2: the average of Ez
        ! over the face, from the corners at i-3/2, i-1/2, i+1/2, and i+3/2
        !$omp parallel do collapse(2) default(none) shared(blk, Ez, ax) private(i,j)
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir) + 1
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                blk%flux(magx_var,ydir,i,j) = &
                    ax(1)*Ez(1,i-1,j) + ax(2)*Ez(1,i,j) + ax(3)*Ez(1,i+1,j) + ax(4)*Ez(1,i+2,j)
            end do
        end do
        !$omp end parallel do

    end subroutine fluxCorrectionsCT4

    subroutine FLICDdivB_hyperdiffusion(blk, U, dBdt)
        ! purpose:   Rate of change of Bx and By from a hyperdiffusion term that damps
        !            the grid scale patterns of B that constrained transport can't. For
        !            flux-CD those are a normal component that alternates every cell
        !            along its own direction, e.g. By alternating in y: the preserved
        !            divergence can't see it and its normal flux is zeroed, so nothing
        !            damps it once a shock seeds it.
        !
        !              dB/dt = -alpha * sum_d (a_d/dl_d) * L_d(B),   L_d = (-delta_d^2)^m / 4^m
        !
        !            for both Bx and By, where delta_d^2 is the 3 point second
        !            difference along direction d, 2m = sim_hyperdiffusionOrder,
        !            alpha = sim_hyperdiffusionStrength, and a_d is the largest
        !            |v_d| + c_f,d on the block. L_d is scaled so that a pattern
        !            alternating every cell along d is damped at the rate
        !            alpha*a_d/dl_d, while a smooth solution only changes at O(dl^(2m-1)).
        !
        !            The coefficients are the same everywhere on the block, so the
        !            term commutes with every constant coefficient difference operator,
        !            including the divergence that FLICDdivB preserves (flux-CD or
        !            flux-CT, at 2nd or 4th order). On a uniform grid with periodic
        !            boundaries the preserved divergence of dB/dt is then L applied to
        !            the preserved divergence of B, which is zero to round off. A
        !            coefficient that varied in space would break this.
        !
        !            The total energy is left alone, so the magnetic energy that is
        !            removed becomes internal energy and the scheme stays conservative.
        !
        ! Inputs:    - blk (gridBlock_t) the block
        !            - U (real array) the conservative variables on blk with
        !              filled guard cells, e.g. the U of an RK substage
        !
        ! Outputs:   - dBdt (real array) the rate of change of Bx and By in the
        !              interior cells, zero in the guard cells
        ! ------------------------------------------------------------
        implicit none
        type(gridBlock_t), intent(in) :: blk
        real, intent(in) :: U(nConsVars, &
                              blk%minIdx(xdir):blk%maxIdx(xdir), &
                              blk%minIdx(ydir):blk%maxIdx(ydir))
        real, intent(out) :: dBdt(magx_var:magy_var, &
                                  blk%minIdx(xdir):blk%maxIdx(xdir), &
                                  blk%minIdx(ydir):blk%maxIdx(ydir))
        ! local variables
        real :: V(nPrimVars), w(-4:4), rate(ndim), BB, xMaxSpeed, yMaxSpeed
        integer :: m, k, i, j

        ! weights of L = (-delta^2)^m/4^m at offsets -m..m, built by applying
        ! (-1, 2, -1)/4 m times. m <= 4 keeps them inside w
        m = sim_hyperdiffusionOrder/2
        w = 0.0
        w(0) = 1.0
        do k=1, m
            w = (2*w - EOSHIFT(w, 1) - EOSHIFT(w, -1))/4
        end do

        ! the largest signal speed along each direction, the same everywhere
        ! on the block (see above)
        xMaxSpeed = 0.0
        yMaxSpeed = 0.0
        !$omp parallel do collapse(2) default(none) shared(blk, U) private(i,j,V,BB) &
        !$omp reduction(max:xMaxSpeed,yMaxSpeed)
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                V = convert_cons2prim(U(:,i,j))
                BB = V(magx_var)**2 + V(magy_var)**2 + V(magz_var)**2
                xMaxSpeed = MAX(xMaxSpeed, ABS(V(velx_var)) + &
                    eigen_c_fs(V(gamm_var), V(dens_var), V(pres_var), BB, V(magx_var), +1.0))
                yMaxSpeed = MAX(yMaxSpeed, ABS(V(vely_var)) + &
                    eigen_c_fs(V(gamm_var), V(dens_var), V(pres_var), BB, V(magy_var), +1.0))
            end do
        end do
        !$omp end parallel do
        rate(xdir) = sim_hyperdiffusionStrength*xMaxSpeed/blk%dl(xdir)
        rate(ydir) = sim_hyperdiffusionStrength*yMaxSpeed/blk%dl(ydir)

        dBdt = 0.0
        !$omp parallel do collapse(2) default(none) shared(blk, U, dBdt, w, m, rate) private(i,j,k)
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                do k=-m, m
                    dBdt(:,i,j) = dBdt(:,i,j) - rate(xdir)*w(k)*U(magx_var:magy_var,i+k,j) &
                                              - rate(ydir)*w(k)*U(magx_var:magy_var,i,j+k)
                end do
            end do
        end do
        !$omp end parallel do

    end subroutine FLICDdivB_hyperdiffusion

    subroutine FLICDdivB_curl(blk, Az, B)
        ! purpose:   Bx and By as the discrete curl of a vector potential Az zhat,
        !            the same discrete curl that the update of B takes of -Ez in the
        !            fluxCorrections routines. The divergence that FLICDdivB preserves
        !            is then zero to round off, which is what an initial condition needs
        !            since the scheme keeps whatever divergence it starts with.
        !
        !            flux-CD: Az is at cell centers and
        !              Bx = D(Az) along y,  By = -D(Az) along x,
        !            with D the 3 point (2nd order) or 5 point (4th order) central
        !            difference. Given cell averages of Az, B is a cell average to
        !            the order of D.
        !
        !            flux-CT: Az is at the corner (i-1/2,j-1/2) and
        !              Bx_{i,j} =  sum_k a_k(x) (Az_{i+k-2,j+1} - Az_{i+k-2,j})/dy
        !              By_{i,j} = -sum_k a_k(y) (Az_{i+1,j+k-2} - Az_{i,j+k-2})/dx
        !            with a = GP_faceToCellWeights at 4th order or (0, 1/2, 1/2, 0) at
        !            2nd order. Given point values of Az, each difference is the exact
        !            average of B over a face and the weights turn it into a cell
        !            average, so B is a cell average to the order of a.
        !
        ! Inputs:    - blk (gridBlock_t) the block
        !            - Az (real array) the vector potential, cell averages at cell
        !              centers for flux-CD or point values at corners for flux-CT,
        !              filled 2 guard cells deep
        !
        ! Outputs:   - B (real array) Bx and By in the interior cells, zero in the
        !              guard cells
        ! ------------------------------------------------------------
        implicit none
        type(gridBlock_t), intent(in) :: blk
        real, intent(in) :: Az(1, blk%minIdx(xdir):blk%maxIdx(xdir), &
                                  blk%minIdx(ydir):blk%maxIdx(ydir))
        real, intent(out) :: B(magx_var:magy_var, &
                               blk%minIdx(xdir):blk%maxIdx(xdir), &
                               blk%minIdx(ydir):blk%maxIdx(ydir))
        ! local variables
        real :: d(-2:2), ax(4), ay(4)
        integer :: k, i, j

        B = 0.0
        if (sim_divBschemeID == sim_fluxCT) then
            if (sim_FLICDorder == 4) then
                ax = GP_faceToCellWeights(:, xdir)
                ay = GP_faceToCellWeights(:, ydir)
            else
                ax = [0.0, 0.5, 0.5, 0.0]
                ay = ax
            end if
            do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
                do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                    do k=1, 4
                        B(magx_var,i,j) = B(magx_var,i,j) &
                            + ax(k)*(Az(1,i+k-2,j+1) - Az(1,i+k-2,j))/blk%dl(ydir)
                        B(magy_var,i,j) = B(magy_var,i,j) &
                            - ay(k)*(Az(1,i+1,j+k-2) - Az(1,i,j+k-2))/blk%dl(xdir)
                    end do
                end do
            end do
        else
            if (sim_FLICDorder == 4) then
                d = [1.0, -8.0, 0.0, 8.0, -1.0]/12.0
            else
                d = [0.0, -0.5, 0.0, 0.5, 0.0]
            end if
            do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
                do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                    do k=-2, 2
                        B(magx_var,i,j) = B(magx_var,i,j) + d(k)*Az(1,i,j+k)/blk%dl(ydir)
                        B(magy_var,i,j) = B(magy_var,i,j) - d(k)*Az(1,i+k,j)/blk%dl(xdir)
                    end do
                end do
            end do
        end if

    end subroutine FLICDdivB_curl

end module FLICDdivB
