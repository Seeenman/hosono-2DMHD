module simulation

    use definitions, only: max_string_length
    use readParamFile, only: readParamFile_int, readParamFile_real, readParamFile_char, readParamFile_logical, &
                             readParamFile_isPresent

    implicit none

    ! eos
    real :: sim_gamma

    ! floor values
    real :: sim_smallB, sim_smallDensity, sim_smallEnergy, sim_smallPressure

    ! solver options
    character(len=max_string_length) :: sim_riemannSolver, sim_BC, &
                                        sim_dataFileBaseName

    ! Riemann solver choices. sim_riemannSolver is converted to one of these
    ! once in simulation_init so that the string isn't compared inside of hot loops
    integer, parameter :: sim_hllcMHD = 1
    integer, parameter :: sim_hllMHD = 2
    integer, parameter :: sim_roeMHD = 3
    integer :: sim_riemannSolverID

    ! output type
    logical :: sim_outputHdf5, sim_outputAscii, sim_forceHydro

    ! maximum number of time steps, output frequency in time step
    integer :: sim_nstepmax, sim_outputFreqStep

    ! order of FLICDdivB (2 or 4)
    integer :: sim_FLICDorder

    ! which divergence of B FLICDdivB preserves. sim_divBscheme is converted
    ! to one of these once in simulation_init
    ! flux-CD: the cell centered central difference (Tóth 2000 section 4.5)
    ! flux-CT: the corner centered one (Tóth 2000 section 4.4)
    character(len=max_string_length) :: sim_divBscheme
    integer, parameter :: sim_fluxCD = 1
    integer, parameter :: sim_fluxCT = 2
    integer :: sim_divBschemeID

    ! hyperdiffusion of Bx and By (see FLICDdivB_hyperdiffusion). The strength is the
    ! damping rate of a mode alternating every cell in units of max wave speed/dx,
    ! zero turns it off. The order is the order of the derivative (2, 4, 6, or 8)
    real :: sim_hyperdiffusionStrength
    integer :: sim_hyperdiffusionOrder

    ! courant number, tmax, output frequency in time
    real :: sim_cfl, sim_tmax, &
                      sim_outputFreqTime

contains

    subroutine simulation_init(paramfile)
        implicit none
        character(len=max_string_length), intent(in) :: paramfile

        write(*,*) "=============================================================="
        write(*,*) "Initializing simulation"
        write(*,*) "--------------------------------------------------------------"

        sim_smallB = readParamFile_real(paramfile, 'sim_smallB')
        sim_smallPressure = readParamFile_real(paramfile, 'sim_smallPressure')
        sim_smallDensity = readParamFile_real(paramfile, 'sim_smallDensity')
        sim_smallEnergy = readParamFile_real(paramfile, 'sim_smallEnergy')
        sim_gamma = readParamFile_real(paramfile, 'sim_gamma')
        sim_riemannSolver = readParamFile_char(paramfile, 'sim_riemannSolver')
        sim_cfl = readParamFile_real(paramfile, 'sim_cfl')
        sim_tmax = readParamFile_real(paramfile, 'sim_tmax')
        sim_nstepmax = readParamFile_int(paramfile, 'sim_nstepmax')
        sim_BC = readParamFile_char(paramfile, 'sim_BC')
        sim_dataFileBaseName = readParamFile_char(paramfile, 'sim_dataFileBaseName')
        sim_outputFreqTime = readParamFile_real(paramfile, 'sim_outputFreqTime')
        sim_outputFreqStep = readParamFile_int(paramfile, 'sim_outputFreqStep')
        sim_outputHdf5 = readParamFile_logical(paramfile, 'sim_outputHdf5')
        sim_outputAscii = readParamFile_logical(paramfile, 'sim_outputAscii')
        sim_forceHydro = readParamFile_logical(paramfile, 'sim_forceHydro')

        ! optional so that parameter files written before the 4th order
        ! FLICDdivB existed keep using the 2nd order one
        sim_FLICDorder = 2
        if (readParamFile_isPresent(paramfile, 'sim_FLICDorder')) then
            sim_FLICDorder = readParamFile_int(paramfile, 'sim_FLICDorder')
        end if
        if ((sim_FLICDorder /= 2) .and. (sim_FLICDorder /= 4)) then
            write(*,*) "==================================================================="
            write(*,*) "Unsupported value of sim_FLICDorder: ", sim_FLICDorder
            write(*,*) "Please check that, in your parameter file, the value of"
            write(*,*) "sim_FLICDorder is set to 2 or 4"
            write(*,*) "==================================================================="
            stop
        end if

        ! optional, flux-CD by default
        sim_divBscheme = 'fluxcd'
        if (readParamFile_isPresent(paramfile, 'sim_divBscheme')) then
            sim_divBscheme = readParamFile_char(paramfile, 'sim_divBscheme')
        end if
        select case (trim(sim_divBscheme))
        case ('fluxcd')
            sim_divBschemeID = sim_fluxCD
        case ('fluxct')
            sim_divBschemeID = sim_fluxCT
        case default
            write(*,*) "==================================================================="
            write(*,*) "Unrecognized choice of div(B) scheme: ", trim(sim_divBscheme)
            write(*,*) "Please check that, in your parameter file, the value of"
            write(*,*) "sim_divBscheme is set to one of fluxcd, fluxct"
            write(*,*) "==================================================================="
            stop
        end select

        ! optional, off by default
        sim_hyperdiffusionStrength = 0.0
        sim_hyperdiffusionOrder = 6
        if (readParamFile_isPresent(paramfile, 'sim_hyperdiffusionStrength')) then
            sim_hyperdiffusionStrength = readParamFile_real(paramfile, 'sim_hyperdiffusionStrength')
        end if
        if (readParamFile_isPresent(paramfile, 'sim_hyperdiffusionOrder')) then
            sim_hyperdiffusionOrder = readParamFile_int(paramfile, 'sim_hyperdiffusionOrder')
        end if
        if ((sim_hyperdiffusionOrder < 2) .or. (sim_hyperdiffusionOrder > 8) .or. &
            (MOD(sim_hyperdiffusionOrder, 2) /= 0)) then
            write(*,*) "==================================================================="
            write(*,*) "Unsupported value of sim_hyperdiffusionOrder: ", sim_hyperdiffusionOrder
            write(*,*) "Please check that, in your parameter file, the value of"
            write(*,*) "sim_hyperdiffusionOrder is set to 2, 4, 6, or 8"
            write(*,*) "==================================================================="
            stop
        end if
        ! SSP-RK3 is stable on the negative real axis down to about -2.51 and a mode
        ! alternating every cell in both directions is damped at up to
        ! 2*sim_hyperdiffusionStrength*(max wave speed)/dx
        if (2*sim_hyperdiffusionStrength*sim_cfl > 2.5) then
            write(*,*) "WARNING: 2*sim_hyperdiffusionStrength*sim_cfl > 2.5, so the hyperdiffusion"
            write(*,*) "         of B is likely unstable with SSP-RK3"
        end if

        ! check the choice of Riemann solver here, once, so that the
        ! Riemann solver routines themselves can stay pure
        select case (trim(sim_riemannSolver))
        case ('hllc', 'hllcmhd')
            sim_riemannSolverID = sim_hllcMHD
        case ('hll', 'hllmhd')
            sim_riemannSolverID = sim_hllMHD
        case ('roe', 'roemhd')
            sim_riemannSolverID = sim_roeMHD
        case default
            write(*,*) "==================================================================="
            write(*,*) "Unrecognized choice of riemann solver: ", trim(sim_riemannSolver)
            write(*,*) "Please check that, in your parameter file, the value of"
            write(*,*) "sim_riemannSolver is set to one of hllc, hllcmhd, hll, hllmhd, roe, roemhd"
            write(*,*) "==================================================================="
            stop
        end select

        write(*,*) "--------------------------------------------------------------"
        write(*,*) "Simulation initialized"
        write(*,*) "=============================================================="

    end subroutine simulation_init

    subroutine simulation_finalize()
        implicit none
        write(*,*) "=============================================================="
        write(*,*) "Simulation variables deallocated (nothing to deallocate)."
        write(*,*) "=============================================================="
    end subroutine simulation_finalize


end module simulation
