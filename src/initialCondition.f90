! Module with subroutines for setting the initial conditions
! for different simulations
!
! Each initial condition is a pure function returning the primitive
! variables at a single point (x,y). Its parameters are read from the
! parameter file into module variables by a matching *_init subroutine.
! initialCondition_set then sets the conservative variables in each cell
! to their cell averages, computed with a 4x4 Gauss-Legendre quadrature
! rule. Setting the cell averages to the pointwise values at cell centers
! instead would introduce an O(dx^2) error into the initial condition.
!
! An initial condition can instead give Bx and By through a pointwise
! vector potential Az. They are then the discrete curl of Az that the
! div(B) control takes (FLICDdivB_curl), so the divergence it preserves
! starts at round off rather than at the truncation error of the cell
! averages of B, which the scheme would otherwise keep for all time.

module initialCondition

    use definitions
    use readParamFile, only: readParamFile_real, readParamFile_char
    use simulation, only: sim_gamma, sim_divBschemeID, sim_fluxCT
    use boundaryConditions, only: boundaryConditions_applyBlk
    use convert, only: convert_prim2cons, convert_cons2prim
    use gridBlock, only: gridBlock_t
    use gridState, only: gridState_t
    use FLICDdivB, only: FLICDdivB_curl

    implicit none

    private

    public :: initialCondition_set

    ! interface that every pointwise initial condition must match
    abstract interface
        pure function pointwiseIC_t(x, y) result(V)
            import :: nPrimVars
            real, intent(in) :: x, y
            real :: V(nPrimVars)
        end function pointwiseIC_t
    end interface

    ! interface for the vector potential Az of an initial condition at a point
    abstract interface
        pure function pointwiseA_t(x, y) result(A)
            real, intent(in) :: x, y
            real :: A
        end function pointwiseA_t
    end interface

    ! 4 point Gauss-Legendre rule on [-1/2, 1/2] used for cell averages. The weights
    ! sum to 1. These are the same points and weights used for a GP radius of 3 in
    ! GP_init, but are defined here so that they are available for every GP_maxRadius
    real, parameter :: gl_a = 0.5*SQRT(3.0/7.0 + 2.0/7.0*SQRT(6.0/5.0))
    real, parameter :: gl_b = 0.5*SQRT(3.0/7.0 - 2.0/7.0*SQRT(6.0/5.0))
    real, parameter :: gl_xi(4) = [-gl_a, -gl_b, gl_b, gl_a]
    real, parameter :: gl_w(4)  = [(18.0-SQRT(30.0))/72.0, (18.0+SQRT(30.0))/72.0, &
                                   (18.0+SQRT(30.0))/72.0, (18.0-SQRT(30.0))/72.0]

    ! explosion2d and sedov2d parameters
    real :: shockCenter_x, shockCenter_y, shockRad
    real, dimension(nPrimVars) :: V_ins, V_out

    ! OrszagTang2D parameters
    real :: OT_U0, OT_dens, OT_B0, OT_pres

    ! isentropicVortex2d parameters
    real :: vortexCenter_x, vortexCenter_y, vortex_beta, vortex_velx, vortex_vely

    ! CPAlfvenWave2d parameters
    real :: wave_dens, wave_pres, wave_Bpar, wave_amp, wave_kx, wave_ky

    ! fieldLoop2d parameters
    real :: loop_A0, loop_R, loop_center_x, loop_center_y, &
            loop_dens, loop_pres, loop_velx, loop_vely, loop_velz

contains

    subroutine initialCondition_set(paramfile, blk, state)
        ! purpose:      Set the initial conditions
        !
        !
        ! Inputs:       - paramfile (character) name of the parameter file
        !               - blk (gridBlock_t) the block to set the initial
        !                 condition on, carrying its own indices and geometry
        !               - state (gridState_t) the fluid state on blk
        !
        ! Outputs:      - state%V (real array) primitive variables at every cell
        !               - state%U (real array) conservative variables at every cell
        ! ------------------------------------------------------------
        implicit none
        character(len=max_string_length), intent(in) :: paramfile
        type(gridBlock_t), intent(in) :: blk
        type(gridState_t), intent(in out) :: state

        character(len=max_string_length) :: IC_type
        procedure(pointwiseIC_t), pointer :: Vpoint => null()
        ! only for initial conditions that give B through a vector potential
        procedure(pointwiseA_t), pointer :: Apoint => null()

        write(*,*) "=============================================================="
        write(*,*) "Setting initial conditions"
        write(*,*) "--------------------------------------------------------------"

        ! read the initial condition to be used from the parameter file
        IC_type = readParamFile_char(paramfile, "IC_type")
        ! read its parameters and pick the function that gives
        ! the primitive variables at a point
        if (trim(IC_type)=="explosion2d") then
            call explosion2d_init(paramfile)
            Vpoint => explosion2d
        else if (trim(IC_type)=="sedov2d") then
            call sedov2d_init(paramfile, blk)
            Vpoint => sedov2d
        else if (trim(IC_type)=="OrszagTang2d") then
            call OrszagTang2D_init(paramfile)
            Vpoint => OrszagTang2D
        else if (trim(IC_type)=="isentropicVortex2d") then
            call isentropicVortex2d_init(paramfile)
            Vpoint => isentropicVortex2d
        else if (trim(IC_type)=="CPAlfvenWave2d") then
            call CPAlfvenWave2d_init(paramfile, blk)
            Vpoint => CPAlfvenWave2d
        else if (trim(IC_type)=="fieldLoop2d") then
            call fieldLoop2d_init(paramfile, blk)
            Vpoint => fieldLoop2d
            Apoint => fieldLoop2dA
        else
            write(*,*) "=========================================================================="
            write(*,*) "Unrecognized choice of initial condition: ", trim(IC_type)
            write(*,*) "Please check that, in your parameter file, the value of"
            write(*,*) "IC_type is set to a valid string, e.g., 'OrszagTang2D'"
            write(*,*) "=========================================================================="
            stop
        end if

        call setCellAverages(blk, state, Vpoint)
        if (associated(Apoint)) call setBfromVectorPotential(blk, state, Apoint)

        ! update boundary conditions because we have only set interior cells so far
        call boundaryConditions_applyBlk(blk, state%U)
        call boundaryConditions_applyBlk(blk, state%V)

        write(*,*) "--------------------------------------------------------------"
        write(*,*) "Initial conditions set"
        write(*,*) "=============================================================="

    end subroutine initialCondition_set

    subroutine setCellAverages(blk, state, Vpoint)
        ! purpose:      Set the conservative variables in every interior cell
        !               to their cell averages, and the primitive variables
        !               from those cell averages.
        !
        !               The conversion to conservative variables is done at each
        !               quadrature point before averaging. Averaging the
        !               primitive variables first and converting afterwards
        !               would be second order accurate because the
        !               conversion is nonlinear (e.g. the average of dens*velx
        !               is not the average of dens times the average of velx).
        !
        !               A 4 point Gauss-Legendre rule is exact for polynomials
        !               of degree 7, so the cell averages are accurate to
        !               O(dx^8).
        !
        ! Inputs:       - blk (gridBlock_t) the block to set the initial
        !                 condition on
        !               - state (gridState_t) the fluid state on blk
        !               - Vpoint (pointwiseIC_t) function returning the
        !                 primitive variables at a point (x,y)
        !
        ! Outputs:      - state%U (real array) cell averages of the conservative
        !                 variables in every interior cell
        !               - state%V (real array) primitive variables computed from
        !                 state%U in every interior cell (the same way the
        !                 time stepper computes them)
        ! ------------------------------------------------------------
        implicit none
        type(gridBlock_t), intent(in) :: blk
        type(gridState_t), intent(in out) :: state
        procedure(pointwiseIC_t) :: Vpoint
        ! local variables
        real :: xq, yq
        integer :: i, j, qx, qy

        do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                state%U(:,i,j) = 0.0
                do qy=1,4
                    yq = blk%y(j) + gl_xi(qy)*blk%dl(ydir)
                    do qx=1,4
                        xq = blk%x(i) + gl_xi(qx)*blk%dl(xdir)
                        state%U(:,i,j) = state%U(:,i,j) + gl_w(qx)*gl_w(qy)*convert_prim2cons(Vpoint(xq, yq))
                    end do
                end do
                state%V(:,i,j) = convert_cons2prim(state%U(:,i,j))
            end do
        end do

    end subroutine setCellAverages

    subroutine setBfromVectorPotential(blk, state, Apoint)
        ! purpose:      Replace Bx and By in every interior cell with the discrete
        !               curl of the vector potential Az zhat that the div(B) control
        !               takes (FLICDdivB_curl), so that the divergence it preserves
        !               is zero to round off. Az is sampled where FLICDdivB_curl
        !               expects it: cell averages (from the same quadrature as
        !               setCellAverages) for flux-CD, point values at the corners for
        !               flux-CT.
        !
        !               The in plane B from the pointwise initial condition must be
        !               zero, so that the total energy of the cell averages only
        !               needs the magnetic energy of the new B added to it.
        !
        ! Inputs:       - blk (gridBlock_t) the block to set the initial
        !                 condition on
        !               - state (gridState_t) the fluid state on blk, with the cell
        !                 averages of the conservative variables already set
        !               - Apoint (pointwiseA_t) function returning Az at a point (x,y)
        !
        ! Outputs:      - state%U (real array) Bx, By, and the total energy updated in
        !                 every interior cell
        !               - state%V (real array) primitive variables recomputed from
        !                 state%U in every interior cell
        ! ------------------------------------------------------------
        implicit none
        type(gridBlock_t), intent(in) :: blk
        type(gridState_t), intent(in out) :: state
        procedure(pointwiseA_t) :: Apoint
        ! local variables
        ! leading dimension of 1 so that boundaryConditions_applyBlk can fill it
        real, allocatable :: Az(:,:,:), B(:,:,:)
        real :: xq, yq
        integer :: i, j, qx, qy

        allocate(Az(1, blk%minIdx(xdir):blk%maxIdx(xdir), &
                       blk%minIdx(ydir):blk%maxIdx(ydir)))
        allocate(B(magx_var:magy_var, blk%minIdx(xdir):blk%maxIdx(xdir), &
                                      blk%minIdx(ydir):blk%maxIdx(ydir)))
        Az = 0.0

        ! Az in the interior, its guard cells come from the boundary conditions
        do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                if (sim_divBschemeID == sim_fluxCT) then
                    ! the corner (i-1/2,j-1/2)
                    Az(1,i,j) = Apoint(blk%x(i) - 0.5*blk%dl(xdir), blk%y(j) - 0.5*blk%dl(ydir))
                else
                    do qy=1,4
                        yq = blk%y(j) + gl_xi(qy)*blk%dl(ydir)
                        do qx=1,4
                            xq = blk%x(i) + gl_xi(qx)*blk%dl(xdir)
                            Az(1,i,j) = Az(1,i,j) + gl_w(qx)*gl_w(qy)*Apoint(xq, yq)
                        end do
                    end do
                end if
            end do
        end do
        call boundaryConditions_applyBlk(blk, Az)

        call FLICDdivB_curl(blk, Az, B)

        do j=blk%strtIdx(ydir), blk%stopIdx(ydir)
            do i=blk%strtIdx(xdir), blk%stopIdx(xdir)
                state%U(magx_var:magy_var,i,j) = B(:,i,j)
                state%U(ener_var,i,j) = state%U(ener_var,i,j) + 0.5*SUM(B(:,i,j)**2)
                state%V(:,i,j) = convert_cons2prim(state%U(:,i,j))
            end do
        end do

    end subroutine setBfromVectorPotential

    subroutine explosion2d_init(paramfile)
        implicit none
        character(len=max_string_length), intent(in) :: paramfile

        ! read required values from parameter file
        shockCenter_x = readParamFile_real(paramfile, "IC_shockCenter_x")
        shockCenter_y = readParamFile_real(paramfile, "IC_shockCenter_y")
        shockRad = readParamFile_real(paramfile, "IC_shockRad")

        V_ins = 0.0
        V_out = 0.0

        ! primitive variables inside of circle
        V_ins(dens_var) = readParamFile_real(paramfile, "IC_densIns")
        V_ins(velx_var) = readParamFile_real(paramfile, "IC_velxIns")
        V_ins(vely_var) = readParamFile_real(paramfile, "IC_velyIns")
        V_ins(velz_var) = readParamFile_real(paramfile, "IC_velzIns")
        V_ins(pres_var) = readParamFile_real(paramfile, "IC_presIns")
        ! primitive variables outside of circle
        V_out(dens_var) = readParamFile_real(paramfile, "IC_densOut")
        V_out(velx_var) = readParamFile_real(paramfile, "IC_velxOut")
        V_out(vely_var) = readParamFile_real(paramfile, "IC_velyOut")
        V_out(velz_var) = readParamFile_real(paramfile, "IC_velzOut")
        V_out(pres_var) = readParamFile_real(paramfile, "IC_presOut")

    end subroutine explosion2d_init

    pure function explosion2d(x, y) result(V)
        implicit none
        real, intent(in) :: x, y
        real :: V(nPrimVars)

        if (sqrt((x-shockCenter_x)**2 + (y-shockCenter_y)**2) <= shockRad) then
            ! inside the circle
            V = V_ins
        else
            ! outside the circle
            V = V_out
        end if

    end function explosion2d

    subroutine sedov2d_init(paramfile, blk)
        ! Initial conditions for 2D sedov test problem
        implicit none
        character(len=max_string_length), intent(in) :: paramfile
        type(gridBlock_t), intent(in) :: blk

        integer :: nn

        ! read required values from parameter file
        shockCenter_x = readParamFile_real(paramfile, "IC_shockCenter_x")
        shockCenter_y = readParamFile_real(paramfile, "IC_shockCenter_y")

        shockRad   = 3.5*MIN(blk%dl(xdir), blk%dl(ydir))

        ! cylindricaly geometry
        nn = 2

        V_ins = 0.0
        V_out = 0.0

        ! primitive variables inside of circle
        V_ins(dens_var) = 1.0
        V_ins(velx_var) = 0.0
        V_ins(vely_var) = 0.0
        V_ins(velz_var) = 0.0
        V_ins(pres_var) = 3*(sim_gamma-1)*1.0/((nn+1)*pi*shockRad**nn)
        ! primitive variables outside of circle
        V_out(dens_var) = 1.0
        V_out(velx_var) = 0.0
        V_out(vely_var) = 0.0
        V_out(velz_var) = 0.0
        V_out(pres_var) = 1e-5

    end subroutine sedov2d_init

    pure function sedov2d(x, y) result(V)
        implicit none
        real, intent(in) :: x, y
        real :: V(nPrimVars)

        if (sqrt((x-shockCenter_x)**2 + (y-shockCenter_y)**2) <= shockRad) then
            ! inside the circle
            V = V_ins
        else
            ! outside the circle
            V = V_out
        end if

    end function sedov2d

    subroutine OrszagTang2D_init(paramfile)
        ! Initial conditions for 2D Orszag Tang mhd test problem
        implicit none
        character(len=max_string_length), intent(in) :: paramfile

        ! read required values from parameter file
        OT_U0   = readParamFile_real(paramfile, "IC_U0")
        OT_dens = readParamFile_real(paramfile, "IC_dens")

        ! set other values accordingly
        OT_B0   = 1/sim_gamma
        OT_pres = 1/sim_gamma

    end subroutine OrszagTang2D_init

    pure function OrszagTang2D(x, y) result(V)
        implicit none
        real, intent(in) :: x, y
        real :: V(nPrimVars)

        V = 0.0
        V(dens_var) =  OT_dens
        V(velx_var) = -OT_U0*SIN(pi*y*2.0)
        V(vely_var) =  OT_U0*SIN(pi*x*2.0)
        V(velz_var) =  0.0
        V(magx_var) = -OT_B0*SIN(pi*y*2.0)
        V(magy_var) =  OT_B0*SIN(pi*x*4.0)
        V(magz_var) =  0.0
        V(pres_var) =  OT_pres

    end function OrszagTang2D

    subroutine isentropicVortex2d_init(paramfile)
        ! Initial conditions for the 2D isentropic vortex advection
        ! problem (Shu 1998), as set up in section 5.1 of Bourgeois and
        ! Lee 2022 "GP-MOOD: A positivity-preserving high-order finite
        ! volume method for hyperbolic conservation laws"
        implicit none
        character(len=max_string_length), intent(in) :: paramfile

        ! read required values from parameter file
        vortexCenter_x = readParamFile_real(paramfile, "IC_vortexCenter_x")
        vortexCenter_y = readParamFile_real(paramfile, "IC_vortexCenter_y")
        vortex_beta    = readParamFile_real(paramfile, "IC_beta")
        vortex_velx    = readParamFile_real(paramfile, "IC_velx")
        vortex_vely    = readParamFile_real(paramfile, "IC_vely")

    end subroutine isentropicVortex2d_init

    pure function isentropicVortex2d(x, y) result(V)
        implicit none
        real, intent(in) :: x, y
        real :: V(nPrimVars)
        ! local variables
        real :: xx, yy, r2

        ! coordinates relative to the center of the vortex
        xx = x - vortexCenter_x
        yy = y - vortexCenter_y
        r2 = xx**2 + yy**2

        V = 0.0
        V(dens_var) = (1.0 - (sim_gamma-1.0)*vortex_beta**2/(8.0*sim_gamma*pi**2)*EXP(1.0-r2))**(1.0/(sim_gamma-1.0))
        V(velx_var) = vortex_velx - vortex_beta/(2.0*pi)*EXP(0.5*(1.0-r2))*yy
        V(vely_var) = vortex_vely + vortex_beta/(2.0*pi)*EXP(0.5*(1.0-r2))*xx
        V(velz_var) = 0.0
        V(pres_var) = V(dens_var)**sim_gamma

    end function isentropicVortex2d

    subroutine CPAlfvenWave2d_init(paramfile, blk)
        ! Initial conditions for the 2D circularly polarized Alfven wave
        ! (Tóth 2000 "The div(B)=0 constraint in shock-capturing MHD codes").
        ! The wave is an exact nonlinear solution, so after one period
        ! (wavelength/Alfven speed) the exact solution is the initial condition.
        implicit none
        character(len=max_string_length), intent(in) :: paramfile
        type(gridBlock_t), intent(in) :: blk
        ! local variables
        real :: nWavesX, nWavesY

        ! read required values from parameter file
        wave_dens = readParamFile_real(paramfile, "IC_dens")
        wave_pres = readParamFile_real(paramfile, "IC_pres")
        wave_Bpar = readParamFile_real(paramfile, "IC_Bpar")
        wave_amp  = readParamFile_real(paramfile, "IC_amp")
        nWavesX   = readParamFile_real(paramfile, "IC_nWavesX")
        nWavesY   = readParamFile_real(paramfile, "IC_nWavesY")

        ! wave vector with a whole number of wavelengths across the domain in
        ! each direction, so that the wave is periodic
        wave_kx = 2.0*pi*nWavesX/(blk%domainEnd(xdir) - blk%domainBeg(xdir))
        wave_ky = 2.0*pi*nWavesY/(blk%domainEnd(ydir) - blk%domainBeg(ydir))

    end subroutine CPAlfvenWave2d_init

    pure function CPAlfvenWave2d(x, y) result(V)
        implicit none
        real, intent(in) :: x, y
        real :: V(nPrimVars)
        ! local variables
        real :: k, nx, ny, phase, Bperp, Bz

        ! unit vector along the wave vector
        k  = SQRT(wave_kx**2 + wave_ky**2)
        nx = wave_kx/k
        ny = wave_ky/k

        ! components of the perturbation perpendicular to the wave vector,
        ! in the plane and out of it
        phase = wave_kx*x + wave_ky*y
        Bperp = wave_amp*SIN(phase)
        Bz    = wave_amp*COS(phase)

        ! the velocity perturbation is +B perturbation/sqrt(dens), so the wave
        ! travels in the -(nx,ny) direction at the Alfven speed Bpar/sqrt(dens)
        V = 0.0
        V(dens_var) =  wave_dens
        V(velx_var) = -ny*Bperp/SQRT(wave_dens)
        V(vely_var) =  nx*Bperp/SQRT(wave_dens)
        V(velz_var) =  Bz/SQRT(wave_dens)
        V(magx_var) =  nx*wave_Bpar - ny*Bperp
        V(magy_var) =  ny*wave_Bpar + nx*Bperp
        V(magz_var) =  Bz
        V(pres_var) =  wave_pres

    end function CPAlfvenWave2d

    subroutine fieldLoop2d_init(paramfile, blk)
        ! Initial conditions for the 2D field loop advection test (Gardiner and
        ! Stone 2005 "An unsplit Godunov method for ideal MHD via constrained
        ! transport", section 5.1). A weak loop of magnetic field (beta ~ 1e6
        ! for the standard parameters) is advected by a uniform flow, so the exact
        ! solution is the initial condition moved by velocity*time. The decay of
        ! the magnetic energy measures the numerical resistivity of the scheme.
        ! The loop is at the center of the domain.
        implicit none
        character(len=max_string_length), intent(in) :: paramfile
        type(gridBlock_t), intent(in) :: blk

        ! read required values from parameter file
        loop_A0   = readParamFile_real(paramfile, "IC_A0")
        loop_R    = readParamFile_real(paramfile, "IC_R")
        loop_dens = readParamFile_real(paramfile, "IC_dens")
        loop_pres = readParamFile_real(paramfile, "IC_pres")
        loop_velx = readParamFile_real(paramfile, "IC_velx")
        loop_vely = readParamFile_real(paramfile, "IC_vely")
        loop_velz = readParamFile_real(paramfile, "IC_velz")

        loop_center_x = 0.5*(blk%domainBeg(xdir) + blk%domainEnd(xdir))
        loop_center_y = 0.5*(blk%domainBeg(ydir) + blk%domainEnd(ydir))

    end subroutine fieldLoop2d_init

    pure function fieldLoop2d(x, y) result(V)
        ! everything but the in plane B, which comes from fieldLoop2dA
        implicit none
        real, intent(in) :: x, y
        real :: V(nPrimVars)

        V = 0.0
        V(dens_var) = loop_dens
        V(velx_var) = loop_velx
        V(vely_var) = loop_vely
        V(velz_var) = loop_velz
        V(pres_var) = loop_pres

    end function fieldLoop2d

    pure function fieldLoop2dA(x, y) result(A)
        ! Az = A0 (R - r) inside the loop and 0 outside, so the field
        ! B = (dAz/dy, -dAz/dx) has magnitude A0 inside the loop and its
        ! field lines are circles around the center
        implicit none
        real, intent(in) :: x, y
        real :: A
        ! local variables
        real :: r

        r = SQRT((x - loop_center_x)**2 + (y - loop_center_y)**2)
        A = loop_A0*MAX(loop_R - r, 0.0)

    end function fieldLoop2dA

end module initialCondition
