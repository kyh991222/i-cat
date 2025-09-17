MODULE i_simple_vars
  USE kinds, ONLY: DP
  USE i_const, ONLY: inf_real
  IMPLICIT NONE
  CHARACTER(LEN=80)::calculation = 'none'
  CHARACTER(len=80)::calculation_allowed(2) = &
                      (/'spin', 'OAM'/)

  LOGICAL::lQE = .FALSE. !< use QE form
  LOGICAL::lUS = .TRUE. !< use USPP correction (in all case)
  REAL(DP), PRIVATE::temperature = 0.0_DP
  REAL(DP)::degauss
  REAL(DP)::E_fermi = inf_real
  REAL(DP)::var_pol(3)
  REAL(DP), ALLOCATABLE::var_nk(:, :)
CONTAINS
  SUBROUTINE i_simple_init()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: prefix_ => prefix, tmp_dir
    USE io_global, ONLY: ionode, ionode_id, qestdin
    USE input_parameters, ONLY: prefix, outdir
    USE read_namelists_module, ONLY: check_namelist_read
    USE i_var, ONLY: eps
    USE i_ppsi, ONLY: lMomentum, lNonlocal
    INTEGER::ios = 0
    CHARACTER(LEN=256), EXTERNAL :: trimcheck
    NAMELIST /icat_simple/ prefix, outdir, &
      calculation, eps, &
      lQE, lUS, & !< spin
      lMomentum, lNonlocal, & !< ppsi
      E_fermi, temperature
    ! read
    CALL e_open_stdin()
    IF (ionode) READ (qestdin, icat_simple, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'icat_simple')
    CALL e_close_stdin()
    ! bcast
    CALL mp_bcast(prefix, ionode_id, intra_image_comm)
    CALL mp_bcast(outdir, ionode_id, intra_image_comm)
    CALL mp_bcast(calculation, ionode_id, intra_image_comm)
    CALL mp_bcast(eps, ionode_id, intra_image_comm)
    CALL mp_bcast(lQE, ionode_id, intra_image_comm)
    CALL mp_bcast(lUS, ionode_id, intra_image_comm)
    CALL mp_bcast(lMomentum, ionode_id, intra_image_comm)
    CALL mp_bcast(lNonlocal, ionode_id, intra_image_comm)
    CALL mp_bcast(E_fermi, ionode_id, intra_image_comm)
    CALL mp_bcast(temperature, ionode_id, intra_image_comm)
    ! check
    IF (.NOT. ANY(calculation == calculation_allowed)) THEN
      CALL errore("i_simple_init", "input calculation('" &
                  //TRIM(calculation)//"') is not proper.", 1)
    END IF
    ! read file
    tmp_dir = trimcheck(outdir)
    prefix_ = TRIM(prefix)
    CALL i_read_file_qe()
  END SUBROUTINE i_simple_init
  ! ================================================== !
  SUBROUTINE i_simple_setup()
    USE constants, ONLY: RYTOEV, K_BOLTZMANN_RY
    USE io_global, ONLY: stdout
    USE klist, ONLY: nks
    USE uspp, ONLY: okvan
    USE i_var, ONLY: eps
    USE i_ppsi, ONLY: i_ppsi_msg
    !
    WRITE (stdout, '(5X, A, D15.6)') "eps: ", eps
    CALL i_ppsi_msg()
    !
    IF ((.NOT. lUS) .AND. okvan) THEN
      WRITE (stdout, '(5X, A,/)') "Warning: USPP correction is off."
      okvan = .FALSE.
    END IF
    !
    IF (E_fermi == inf_real) THEN
      WRITE (stdout, '(5X, A)') "Fermi Energy not given from input."
      WRITE (stdout, '(5X, A)') "Use PW output for Fermi Energy."
      CALL e_Ef(E_fermi)
    ELSE
      WRITE (stdout, '(5X, A)') "Fermi Energy given from input"
      E_fermi = E_fermi/RYTOEV
    END IF
    WRITE (stdout, '(5X, A, F10.4,/)') "Fermi Energy (eV):", E_fermi*RYTOEV
    IF (temperature == 0.0_DP) THEN
      degauss = 1.0D-12 !< small value
    END IF
    degauss = 1.0_DP/(temperature*K_BOLTZMANN_RY)
    !
    var_pol = 0.0_DP
  END SUBROUTINE i_simple_setup
  ! ================================================== !
  SUBROUTINE i_simple_fin()
  END SUBROUTINE i_simple_fin
  ! ================================================== !
  SUBROUTINE i_simple_end_clock()
  END SUBROUTINE i_simple_end_clock
END MODULE i_simple_vars
