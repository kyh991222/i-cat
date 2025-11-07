MODULE i_simple_vars
  USE kinds, ONLY: DP
  USE i_const, ONLY: inf_real
  IMPLICIT NONE
  CHARACTER(LEN=80), PRIVATE::calculation = 'none'
  INTEGER::cal_num
  LOGICAL::lMix = .FALSE. !< to compute (pi_p * pi_NL) contribution
  LOGICAL::lQE = .FALSE. !< use QE form
  LOGICAL::lwrite_hermite = .FALSE. !< write Hermite check result
  REAL(DP)::var_pol(3)
  REAL(DP), ALLOCATABLE::var_nk(:, :)
CONTAINS
  SUBROUTINE i_simple_init()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_global, ONLY: ionode, ionode_id, qestdin
    USE read_namelists_module, ONLY: check_namelist_read
    USE e_io_input, ONLY: prefix, outdir, &
                          e_open_input, e_close_input, &
                          e_io_bcast, e_read_qe
    USE e_Ef, ONLY: E_fermi, temperature
    USE e_var, ONLY: eps, eta
    USE i_ppsi, ONLY: lMomentum, lNonlocal, lUS, i_ppsi_bcast
    INTEGER::ios = 0
    CHARACTER(LEN=256), EXTERNAL :: trimcheck
    NAMELIST /icat_simple/ prefix, outdir, &
      calculation, eps, eta, lMix, lwrite_hermite, &
      lQE, & !< spin
      lMomentum, lNonlocal, lUS, & !< ppsi
      E_fermi, temperature
    ! read
    CALL e_open_input()
    IF (ionode) READ (qestdin, icat_simple, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'icat_simple')
    CALL e_close_input()
    ! bcast
    CALL e_io_bcast(intra_image_comm)
    CALL mp_bcast(calculation, ionode_id, intra_image_comm)
    CALL mp_bcast(eps, ionode_id, intra_image_comm)
    CALL mp_bcast(lMix, ionode_id, intra_image_comm)
    CALL mp_bcast(lwrite_hermite, ionode_id, intra_image_comm)
    CALL mp_bcast(lQE, ionode_id, intra_image_comm)
    CALL mp_bcast(lUS, ionode_id, intra_image_comm)
    CALL mp_bcast(lMomentum, ionode_id, intra_image_comm)
    CALL mp_bcast(lNonlocal, ionode_id, intra_image_comm)
    CALL mp_bcast(lUS, ionode_id, intra_image_comm)
    CALL mp_bcast(E_fermi, ionode_id, intra_image_comm)
    CALL mp_bcast(temperature, ionode_id, intra_image_comm)
    ! check
    SELECT CASE (TRIM(calculation))
    CASE ('velocity')
      cal_num = 0
    CASE ('spin')
      cal_num = 1
    CASE ('OAM')
      cal_num = 2
    CASE ('rxp')
      cal_num = 3
    CASE ('rHr')
      cal_num = 4
      CALL errore("i_simple_init", "rHr is deprecated.", 1)
    CASE DEFAULT
      CALL errore("i_simple_init", "input calculation('" &
                  //TRIM(calculation)//"') is not proper.", 1)
    END SELECT
    CALL i_ppsi_bcast()
    IF (lMix) THEN
      IF (.NOT. (lMomentum .AND. lNonlocal)) &
        CALL errore("i_simple_init", &
                    "lMix is true, but lMomentum and lNonlocal are not both true.", 1)
      IF (cal_num /= 2) &
        CALL errore("i_simple_init", &
                    "lMix is true, but not implemented.", 1)
    END IF
    ! read file
    CALL e_read_qe()
  END SUBROUTINE i_simple_init
  ! ================================================== !
  SUBROUTINE i_simple_setup()
    USE constants, ONLY: RYTOEV, K_BOLTZMANN_RY
    USE io_global, ONLY: stdout
    USE uspp, ONLY: okvan
    !
    WRITE (stdout, '(A)') '# Calculation: '//TRIM(calculation)
    CALL c_setup()
    IF (lMix) &
      WRITE (stdout, '(5X, A)') 'lMix is true. Compute (pi_p * pi_NL) contribution.'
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
