SUBROUTINE e_open_stdin()
  USE mp, ONLY: mp_bcast
  USE mp_images, ONLY: intra_image_comm
  USE io_global, ONLY: ionode, ionode_id
  USE open_close_input_file, ONLY: open_input_file
  IMPLICIT NONE
  INTEGER::ierr
  IF (ionode) ierr = open_input_file()
  CALL mp_bcast(ierr, ionode_id, intra_image_comm)
  IF (ierr > 0) CALL errore('i_read_input', 'Error opening input file', ierr)
END SUBROUTINE e_open_stdin
!
SUBROUTINE e_close_stdin()
  USE io_global, ONLY: ionode
  USE open_close_input_file, ONLY: close_input_file
  IMPLICIT NONE
  INTEGER::ierr
  IF (ionode) ierr = close_input_file()
END SUBROUTINE e_close_stdin
