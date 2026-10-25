module timeStep

    use definitions, only: xdir, ydir, nConsVars
    use gridBlock, only: gridBlock_t
    use gridState, only: gridState_t
    use convert, only: convert_cons2prim
    use boundaryConditions, only: boundaryConditions_applyBlk, boundaryConditions_applyMOOD
    use reconstruct, only: reconstruct_faceValsWithGP
    use getFluxes, only: getFluxes_
    use GP, only: GP_maxRadius
    use detect, only: detect_ALL
    use GPCT, only: GPCT_correctFluxes
    use simulation, only: sim_timeIntegratorID, sim_rk3, sim_ssprk104, sim_ssprk54

    implicit none

    private

    public :: timeStep_advanceSolution

contains

    subroutine timeStep_advanceSolution(dt, blk, state)
        implicit none
        real, intent(in) :: dt
        type(gridBlock_t), intent(in out) :: blk
        type(gridState_t), intent(in out) :: state
        ! local variables
        integer :: i, j

        select case (sim_timeIntegratorID)
        case (sim_rk3)
            state%U = timeStep_RK3(dt, blk, state%U)
        case (sim_ssprk104)
            state%U = timeStep_SSPRK104(dt, blk, state%U)
        case (sim_ssprk54)
            state%U = timeStep_SSPRK54(dt, blk, state%U)
        end select

        !$omp parallel do collapse(2) default(none) shared(state) private(i,j)
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                state%V(:,i,j) = convert_cons2prim(state%U(:,i,j))
            end do
        end do
        !$omp end parallel do

        call boundaryConditions_applyBlk(blk, state%U)
        call boundaryConditions_applyBlk(blk, state%V)
        
    end subroutine timeStep_advanceSolution

    function timeStep_forwardEuler(dt, blk, U) result(Unew)
        ! purpose:   TODO
        !            
        ! 
        ! Inputs:    - blk (gridBlock_t) the block on which to reconstruct
        !              pointwise values at cell faces
        !            - U (real array) the conservative variables on blk
        !              to advance, e.g., grid_state%U or the U of an RK
        !              substage
        !            
        ! Outputs:   TODO
        !            
        !            
        !            
        ! ------------------------------------------------------------
        implicit none
        real, intent(in) :: dt
        type(gridBlock_t), intent(in out) :: blk
        real, intent(in) :: U(nConsVars, &
                              blk%minIdx(xdir):blk%maxIdx(xdir), &
                              blk%minIdx(ydir):blk%maxIdx(ydir))
        real :: Unew(nConsVars, &
                     blk%minIdx(xdir):blk%maxIdx(xdir), &
                     blk%minIdx(ydir):blk%maxIdx(ydir))
        ! local variables
        real :: dx, dy
        integer :: i, j
        logical :: exit_mood_loop

        dx = blk%dl(xdir)
        dy = blk%dl(ydir)

        ! start each RK substage with full high order reconstruction
        ! and compute everything on the first pass of the MOOD loop
        blk%scheme = GP_maxRadius
        blk%recompute = .true.
        blk%recomputeUpdate = .true.

        exit_mood_loop = .false.

        ! The MOOD loop
        do while(.not. exit_mood_loop)

            ! reconstruct face values at all quadrature points at the correct
            ! order based on blk%scheme. blk%scheme holds the radius of the
            ! GP method to be used in each cell. 
            call reconstruct_faceValsWithGP(blk, U)

            ! fill in fluxes. Don't need to pass in U because this reads
            ! directly from blk%faceVals which was updated by
            ! reconstruct_faceValsWithGP using whatever substage value of U
            ! we are on.
            ! This fills in blk%fluxRaw as well as blk%flux.
            call getFluxes_(blk)

            ! replace the fluxes of the magnetic field with the GPCT ones,
            ! which keep its corner divergence at round off.
            ! blk%fluxRaw isn't changed by this subroutine, only blk%flux is
            call GPCT_correctFluxes(blk)

            ! only cells flagged by the MOOD loop have new fluxes. Unew
            ! keeps the values from the last pass everywhere else

            !$omp parallel do collapse(2) default(none) shared(blk,U,Unew,dt,dx,dy) private(i,j)
            do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
                do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                    if (blk%recomputeUpdate(i,j)) then
                        ! the unsplit finite volume update
                        Unew(:,i,j) = U(:,i,j) &
                            - (dt/dx)*(blk%flux(:,xdir,i+1,j) - blk%flux(:,xdir,i,j)) &
                            - (dt/dy)*(blk%flux(:,ydir,i,j+1) - blk%flux(:,ydir,i,j))
                    end if
                end do
            end do
            !$omp end parallel do

            ! updates the order of the scheme used (via blk%scheme)
            ! as well as the recompute flags
            call detect_ALL(blk, U, Unew, exit_mood_loop)

            ! propagate the changes to blk%scheme and the recompute flags
            ! from the interior cells into the guard cells
            call boundaryConditions_applyMOOD(blk)

        end do

    end function timeStep_forwardEuler

    function timeStep_RK3(dt, blk, U) result(Unew)
        ! purpose:   TODO
        !            
        ! 
        ! Inputs:    - blk (gridBlock_t) the block on which to reconstruct
        !              pointwise values at cell faces
        !            - U (real array) the conservative variables on blk
        !              to advance, e.g., grid_state%U or the U of an RK
        !              substage
        !            
        ! Outputs:   TODO
        !            
        !            
        !            
        ! ------------------------------------------------------------
        implicit none
        real, intent(in) :: dt
        type(gridBlock_t), intent(in out) :: blk
        real, intent(in) :: U(nConsVars, &
                              blk%minIdx(xdir):blk%maxIdx(xdir), &
                              blk%minIdx(ydir):blk%maxIdx(ydir))
        real :: Unew(nConsVars, &
                     blk%minIdx(xdir):blk%maxIdx(xdir), &
                     blk%minIdx(ydir):blk%maxIdx(ydir))
        ! local variables
        real, dimension(nConsVars, &
            blk%minIdx(xdir):blk%maxIdx(xdir), &
            blk%minIdx(ydir):blk%maxIdx(ydir)) :: U1, U2, U3

        U1 = timeStep_forwardEuler(dt, blk, U)
        call boundaryConditions_applyBlk(blk, U1)
        U2 = timeStep_forwardEuler(dt, blk, U1)
        call boundaryConditions_applyBlk(blk, U2)
        U2 = (3*U+U2)/4.0
        call boundaryConditions_applyBlk(blk, U2)
        U3 = timeStep_forwardEuler(dt, blk, U2)
        call boundaryConditions_applyBlk(blk, U3)
        Unew = (U + 2*U3)/3.0

    end function timeStep_RK3

    function timeStep_SSPRK104(dt, blk, U) result(Unew)
        ! purpose:   advance U by dt with the ten stage, fourth order SSP
        !            Runge-Kutta method of Ketcheson (2008, SIAM J. Sci.
        !            Comput. 30, 2113) in its two register form. Every stage
        !            is a forward Euler step of dt/6, so the MOOD loop runs
        !            on each stage and the SSP coefficient is 6: dt can be
        !            6 times the forward Euler limit, against 1 for RK3.
        !            The linear stability limit with 7th order upwind
        !            reconstruction is only about 2.3 times RK3's, so where
        !            that limit sets dt this costs more per unit time than
        !            RK3; it pays off through its 4th order accuracy.
        !
        ! Inputs:    - dt (real) the time step
        !            - blk (gridBlock_t) the block U lives on
        !            - U (real array) the conservative variables at time t
        !
        ! Outputs:   - Unew (real array) the conservative variables at t + dt
        ! ------------------------------------------------------------
        implicit none
        real, intent(in) :: dt
        type(gridBlock_t), intent(in out) :: blk
        real, intent(in) :: U(nConsVars, &
                              blk%minIdx(xdir):blk%maxIdx(xdir), &
                              blk%minIdx(ydir):blk%maxIdx(ydir))
        real :: Unew(nConsVars, &
                     blk%minIdx(xdir):blk%maxIdx(xdir), &
                     blk%minIdx(ydir):blk%maxIdx(ydir))
        ! local variables
        real, dimension(nConsVars, &
            blk%minIdx(xdir):blk%maxIdx(xdir), &
            blk%minIdx(ydir):blk%maxIdx(ydir)) :: q1, q2
        integer :: s

        q1 = U
        do s=1,5
            q1 = timeStep_forwardEuler(dt/6.0, blk, q1)
            call boundaryConditions_applyBlk(blk, q1)
        end do
        q2 = (U + 9*q1)/25.0
        q1 = 15*q2 - 5*q1
        call boundaryConditions_applyBlk(blk, q2)
        call boundaryConditions_applyBlk(blk, q1)
        do s=6,9
            q1 = timeStep_forwardEuler(dt/6.0, blk, q1)
            call boundaryConditions_applyBlk(blk, q1)
        end do
        ! the last stage, q2 + (3/5) q1 + (dt/10) F(q1), as a forward Euler step of dt/6
        q1 = timeStep_forwardEuler(dt/6.0, blk, q1)
        Unew = q2 + 3*q1/5.0

    end function timeStep_SSPRK104

    function timeStep_SSPRK54(dt, blk, U) result(Unew)
        ! purpose:   advance U by dt with the five stage, fourth order SSP
        !            Runge-Kutta method of Spiteri and Ruuth (2002, SIAM J.
        !            Numer. Anal. 40, 469), SSP coefficient 1.508. In Shu-Osher
        !            form, with L = -div F,
        !              U1 = U + b10 dt L(U)
        !              U2 = a20 U + a21 U1 + b21 dt L(U1)
        !              U3 = a30 U + a32 U2 + b32 dt L(U2)
        !              U4 = a40 U + a43 U3 + b43 dt L(U3)
        !              Unew = a52 U2 + a53 U3 + b53 dt L(U3) + a54 U4 + b54 dt L(U4)
        !            Every dt L term is positive; flipping the sign of the
        !            b53 term breaks even first order. Each pair a U + b dt L(U)
        !            is done as a forward Euler step of (b/a) dt so that the
        !            MOOD loop runs on it, and b43/a43 = b53/a53 lets the
        !            U3 step be shared by U4 and Unew.
        !            The published 15 digit a52, a53, a54 sum to 1 + 9e-16, which
        !            scales U by that much every step (a drift that grows with
        !            the number of steps, ~2e-12 after 2000 steps). So every
        !            convex combination is written as x + a (y - x), with a20,
        !            a30, a40 and a52 implied by their rows summing to 1.
        !            For 7th order reconstruction its linear stability limit is
        !            about 1.5 times RK3's, so it costs about 8% more than RK3
        !            per unit time where that limit sets dt.
        !
        ! Inputs:    - dt (real) the time step
        !            - blk (gridBlock_t) the block U lives on
        !            - U (real array) the conservative variables at time t
        !
        ! Outputs:   - Unew (real array) the conservative variables at t + dt
        ! ------------------------------------------------------------
        implicit none
        real, intent(in) :: dt
        type(gridBlock_t), intent(in out) :: blk
        real, intent(in) :: U(nConsVars, &
                              blk%minIdx(xdir):blk%maxIdx(xdir), &
                              blk%minIdx(ydir):blk%maxIdx(ydir))
        real :: Unew(nConsVars, &
                     blk%minIdx(xdir):blk%maxIdx(xdir), &
                     blk%minIdx(ydir):blk%maxIdx(ydir))
        ! local variables
        real, dimension(nConsVars, &
            blk%minIdx(xdir):blk%maxIdx(xdir), &
            blk%minIdx(ydir):blk%maxIdx(ydir)) :: U1, U2, U3
        real, parameter :: b10 = 0.391752226571890
        real, parameter :: a21 = 0.555629506348765, b21 = 0.368410593050371
        real, parameter :: a32 = 0.379898148511597, b32 = 0.251891774271694
        real, parameter :: a43 = 0.821920045606868, b43 = 0.544974750228521
        real, parameter :: a53 = 0.096059710526147, a54 = 0.386708617503269, b54 = 0.226007483236906

        U1 = timeStep_forwardEuler(b10*dt, blk, U)
        call boundaryConditions_applyBlk(blk, U1)
        U2 = U + a21*(timeStep_forwardEuler((b21/a21)*dt, blk, U1) - U)
        call boundaryConditions_applyBlk(blk, U2)
        U3 = U + a32*(timeStep_forwardEuler((b32/a32)*dt, blk, U2) - U)
        call boundaryConditions_applyBlk(blk, U3)
        ! U3 + (b43/a43) dt L(U3), used by both U4 and Unew
        U3 = timeStep_forwardEuler((b43/a43)*dt, blk, U3)
        call boundaryConditions_applyBlk(blk, U3)
        ! U1 now holds U4
        U1 = U + a43*(U3 - U)
        call boundaryConditions_applyBlk(blk, U1)
        Unew = U2 + a53*(U3 - U2) + a54*(timeStep_forwardEuler((b54/a54)*dt, blk, U1) - U2)

    end function timeStep_SSPRK54

end module timeStep
