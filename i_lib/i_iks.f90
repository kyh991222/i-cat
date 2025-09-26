SUBROUTINE iks_start(iks, code)
  USE kinds, ONLY: DP
  USE wvfct, ONLY: current_k
  USE lsda_mod, ONLY: lsda, current_spin, isk
  USE e_wvfct, ONLY: npw, ngk, get_evc
  IMPLICIT NONE
  INTEGER, INTENT(IN)::iks
  CHARACTER(LEN=*), INTENT(IN) :: code
  npw = ngk(iks)
  current_k = iks
  IF (lsda) current_spin = isk(iks)
  IF (MOD(iks, 25) == 1) CALL print_iks(iks - 1, code)
  !
  CALL get_evc(iks)
END SUBROUTINE iks_start
!
SUBROUTINE print_iks(iks, code)
  USE kinds, ONLY: DP
  USE io_global, ONLY: stdout, ionode
  USE e_wvfct, ONLY: nks
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: iks
  CHARACTER(LEN=*), INTENT(IN) :: code
  REAL(DP), EXTERNAL::get_clock

  IF (ionode) THEN
    WRITE (stdout, 9999) iks, nks, get_clock(code)
    FLUSH (stdout)
  END IF
9999 FORMAT(5X, "k-points: ", I7, " / ", I7, " (Elapsed: ", F10.1, " secs)")
END SUBROUTINE print_iks
