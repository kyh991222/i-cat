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
  SUBROUTINE init_evc()
    USE io_files, ONLY: iunwfc, nwordwfc, tmp_dir, diropn
    LOGICAL::exst
    INTEGER::iks
    INTEGER, EXTERNAL :: find_free_unit
    !
    iunwfc = find_free_unit()
    CALL diropn(iunwfc, 'wfc', 2*nwordwfc, exst, tmp_dir)
  END SUBROUTINE init_evc
  SUBROUTINE get_evc(iks)
    USE buffers, ONLY: get_buffer
    USE io_files, ONLY: iunwfc, nwordwfc
    INTEGER, INTENT(IN)::iks
    !
#ifdef __OPENMP
    CALL init_evc()
#endif
    CALL get_buffer(evc, nwordwfc, iunwfc, iks)
#ifdef __OPENMP
    CLOSE (iunwfc, STATUS='KEEP')
#endif
  END SUBROUTINE get_evc
END MODULE e_wvfct
