SUBROUTINE i_write_klist(iounit, fname)
  USE io_files, ONLY: ionode
  USE klist, ONLY: xk, nkstot
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: iounit
  CHARACTER(LEN=*), INTENT(IN) :: fname
  INTEGER::iks
  !
  IF (.NOT. ionode) RETURN
  OPEN (iounit, file=fname)
  WRITE (iounit, 1998) "iks", "kx", "ky", "kz"
  DO iks = 1, nkstot
    WRITE (iounit, 1999) iks, xk(1:3, iks)
  END DO
  CLOSE (iounit)
1998 FORMAT("#", 9999(A13, ","))
1999 FORMAT(1X, I13, 6(1X, F13.8))
END SUBROUTINE i_write_klist
