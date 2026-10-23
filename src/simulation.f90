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

    ! order of the GPCT div(B) control (2, 4, 6, or 8, see GPCT.f90)
    integer :: sim_GPCTorder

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

        ! optional, GPCT-4 by default
        sim_GPCTorder = 4
        if (readParamFile_isPresent(paramfile, 'sim_GPCTorder')) then
            sim_GPCTorder = readParamFile_int(paramfile, 'sim_GPCTorder')
        end if
        if (ALL(sim_GPCTorder /= [2, 4, 6, 8])) then
            write(*,*) "==================================================================="
            write(*,*) "Unsupported value of sim_GPCTorder: ", sim_GPCTorder
            write(*,*) "Please check that, in your parameter file, the value of"
            write(*,*) "sim_GPCTorder is set to 2, 4, 6, or 8"
            write(*,*) "==================================================================="
            stop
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
