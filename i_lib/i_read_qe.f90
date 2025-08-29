SUBROUTINE i_read_file_qe()
  USE io_files, ONLY: nwordwfc
  USE wvfct, ONLY: nbnd, npwx
  USE noncollin_module, ONLY: npol
  IMPLICIT NONE
  LOGICAL::needwf = .TRUE.
  CALL read_file_new(needwf)
  nwordwfc = nbnd*npwx*npol
END SUBROUTINE i_read_file_qe
