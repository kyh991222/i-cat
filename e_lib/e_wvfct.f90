!... major wvfct values for convenient
MODULE e_wvfct
  USE kinds, ONLY: DP
  !... evc values
  USE lsda_mod, ONLY: lsda
  USE noncollin_module, ONLY: noncolin
  !... evc range
  USE wvfct, ONLY: npwx, nbnd
  USE klist, ONLY: nks
  USE noncollin_module, ONLY: npol
  !... evc loop
  USE klist, ONLY: ngk, igk_k
  IMPLICIT NONE
  SAVE
  !... variables to applying thread private.
  INTEGER ::  npw
  !! the number of plane waves
  !$OMP THREADPRIVATE(npw)
  COMPLEX(DP), ALLOCATABLE::evc(:, :)
  !! wavefunctions in the PW basis set.
  !! noncolinear case: first index is a combined PW + spin index
  !$OMP THREADPRIVATE(evc)
  !
  ! COMPLEX(DP), ALLOCATABLE::e_evc(:, :, :)
  !< total wavefunctions in the form of evc(:, :, ik)
  !< size (npwx*npol, nbnd, nks)
CONTAINS
  SUBROUTINE get_evc(iks)
    USE io_files, ONLY: restart_dir
    USE pw_restart_new, ONLY: read_collected_wfc
    INTEGER, INTENT(IN)::iks
    CALL read_collected_wfc(restart_dir(), iks, evc)
  END SUBROUTINE get_evc
END MODULE e_wvfct
