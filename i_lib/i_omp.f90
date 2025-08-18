MODULE i_omp
  USE kinds, ONLY: DP
  IMPLICIT NONE
CONTAINS
  SUBROUTINE i_read_mem_kb()
    USE io_files, ONLY: ionode
    CHARACTER(len=256) :: line
    INTEGER(DP) :: rss_kb, hwm_kb
    INTEGER :: u, ios
    !
    ! IF (.NOT. ionode) RETURN
    rss_kb = -1_DP; hwm_kb = -1_DP

    OPEN (newunit=u, file="/proc/self/status", status="old", action="read", iostat=ios)
    IF (ios /= 0) RETURN

    DO
      READ (u, '(A)', iostat=ios) line
      IF (ios /= 0) EXIT
      IF (INDEX(line, "VmRSS:") == 1) READ (line(7:), *) rss_kb
      IF (INDEX(line, "VmHWM:") == 1) READ (line(7:), *) hwm_kb
    END DO
    CLOSE (u)
    WRITE (*, '(5X,"Maximum Memory Usage (KB): ", I8)') hwm_kb
  END SUBROUTINE i_read_mem_kb

END MODULE i_omp
