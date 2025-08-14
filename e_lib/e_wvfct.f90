!... major wvfct values for convenient
MODULE e_wvfct
  USE kinds, ONLY: DP
  !... evc values
  USE wavefunctions, ONLY: evc
  USE lsda_mod, ONLY: lsda
  USE noncollin_module, ONLY: noncolin
  !... evc range
  USE wvfct, ONLY: npwx, nbnd
  USE klist, ONLY: nks
  USE noncollin_module, ONLY: npol
  !... evc loop
  USE wvfct, ONLY: npw
  USE klist, ONLY: ngk, igk_k
  IMPLICIT NONE
  SAVE
  COMPLEX(DP), ALLOCATABLE::e_evc(:, :, :)
  !< total wavefunctions in the form of evc(:, :, ik)
  !< size (npwx*npol, nbnd, nks)

CONTAINS
  SUBROUTINE init_evc()
    USE io_files, ONLY: iunwfc, nwordwfc, tmp_dir, diropn
    USE wavefunctions, ONLY: evc
    LOGICAL::exst
    INTEGER::iks
    INTEGER, EXTERNAL :: find_free_unit
    !
    iunwfc = find_free_unit()
    CALL diropn(iunwfc, 'wfc', 2*nwordwfc, exst, tmp_dir)
    evc(:, :) = DCMPLX(0.0D0, 0.0D0)
  END SUBROUTINE init_evc
  SUBROUTINE get_evc(iks)
    USE buffers, ONLY: get_buffer
    USE io_files, ONLY: nwordwfc, iunwfc
    INTEGER, INTENT(IN)::iks
    CALL get_buffer(evc, nwordwfc, iunwfc, iks)
  END SUBROUTINE get_evc
END MODULE e_wvfct
