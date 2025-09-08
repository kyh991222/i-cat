!... major wvfct values for convenient
MODULE e_wvfct
  USE kinds, ONLY: DP
  !... evc values
  USE lsda_mod, ONLY: lsda
  USE noncollin_module, ONLY: noncolin
  USE wavefunctions, ONLY: evc
  !... evc range
  USE wvfct, ONLY: npwx, npw, nbnd
  USE klist, ONLY: nks
  USE noncollin_module, ONLY: npol
  !... evc loop
  USE klist, ONLY: ngk, igk_k
  IMPLICIT NONE
  SAVE
CONTAINS
  SUBROUTINE get_evc(iks)
    USE io_files, ONLY: restart_dir
    USE pw_restart_new, ONLY: read_collected_wfc
    INTEGER, INTENT(IN)::iks
    CALL read_collected_wfc(restart_dir(), iks, evc)
  END SUBROUTINE get_evc
END MODULE e_wvfct
