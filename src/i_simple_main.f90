PROGRAM i_simple
  USE kinds, ONLY: DP
  USE io_files, ONLY: stdout
  USE e_wvfct, ONLY: nbnd, nks, npwx, npol, evc
  USE i_simple_vars, ONLY: i_simple_init, i_simple_setup, &
                           i_simple_fin, i_simple_end_clock
  IMPLICIT NONE
  INTEGER::iks
  COMPLEX(DP), ALLOCATABLE::O_psi(:, :) !< (G,n) O_a|c_nk(G)> (O: Operator)
  COMPLEX(DP), ALLOCATABLE::O_mat(:) !< (n,m) <nk|O_a|mk>

  !> init
  CALL e_env("i_simple")
  CALL i_simple_init()
  CALL e_init()
  CALL i_simple_setup()
  FLUSH (stdout)

  !> calc
  CALL i_simple_calc_init()

  DO iks = 1, nks
    CALL iks_start(iks, 'i_simple')
    CALL i_simple_calc_body()
  END DO

  CALL print_iks(nks, 'i_simple')
  CALL i_simple_calc_fin()

  !> end
  CALL i_simple_fin()
  CALL i_fin()
  CALL i_simple_end_clock()
  CALL e_fin("i_simple", __DATE__, __TIME__)
  STOP

9999 FORMAT(5X, "k-points: ", I7, " / ", I7, " (Elapsed: ", F10.1, " secs)")
CONTAINS
  SUBROUTINE i_simple_calc_init()
    USE i_simple_vars, ONLY: calculation
    IMPLICIT NONE
    WRITE (stdout, '(A)') '# Calculation: '//TRIM(calculation)
    ALLOCATE (O_psi(npwx*npol, nbnd))
    ALLOCATE (O_mat(nbnd))
    IF (calculation == 'spin') THEN
      CALL i_simple_spin_init()
    ELSE IF (calculation == 'OAM' &
             .OR. calculation == 'rxp') THEN
      CALL i_simple_oam_init()
    END IF
  END SUBROUTINE i_simple_calc_init
! ================================================== !
  SUBROUTINE i_simple_calc_body()
    USE kinds, ONLY: DP
    USE e_wvfct, ONLY: npw, nbnd
    USE i_simple_vars, ONLY: calculation
    IMPLICIT NONE
    IF (calculation == 'spin') THEN
      CALL i_simple_spin_body(O_psi, O_mat, iks)
    ELSE IF (calculation == 'OAM' &
             .OR. calculation == 'rxp') THEN
      CALL i_simple_oam_body(iks)
    END IF
  END SUBROUTINE i_simple_calc_body
! ================================================== !
  SUBROUTINE i_simple_calc_fin()
    USE i_simple_vars, ONLY: calculation
    IMPLICIT NONE
    IF (calculation == 'spin') THEN
      CALL i_simple_spin_fin()
    ELSE IF (calculation == 'OAM' &
             .OR. calculation == 'rxp') THEN
      CALL i_simple_oam_fin()
    END IF
  END SUBROUTINE i_simple_calc_fin
END PROGRAM i_simple
