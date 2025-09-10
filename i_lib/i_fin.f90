SUBROUTINE i_fin()
  USE io_global, ONLY: ionode
  IMPLICIT NONE
  CALL stop_clock('calculation')
  IF (ionode) CALL i_read_mem_kb()
  CALL print_clock_pw()
  CALL print_clock('init')
  CALL print_clock('calculation')
END SUBROUTINE i_fin
