!> C = A-A^H
SUBROUTINE c_A_AH(m, A_mat, C_mat)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER, INTENT(IN)::m
  COMPLEX(DP), INTENT(IN)::A_mat(m, m)
  COMPLEX(DP), INTENT(OUT)::C_mat(m, m)
  INTEGER::idx, jdx
  !
  DO jdx = 1, m
    DO idx = 1, m
      C_mat(idx, jdx) = A_mat(idx, jdx) - CONJG(A_mat(jdx, idx))
    END DO
  END DO
END SUBROUTINE c_A_AH
SUBROUTINE c_write_Hermite(m, A_mat, iks)
  USE kinds, ONLY: DP
  USE mp_pools, ONLY: my_pool_id
  USE klist, ONLY: nkstot
  IMPLICIT NONE
  INTEGER, INTENT(IN)::m
  COMPLEX(DP), INTENT(IN)::A_mat(m, m)
  INTEGER, INTENT(IN)::iks
  INTEGER::idx, jdx
  COMPLEX(DP)::max_diff
  COMPLEX(DP)::C_mat(m, m)
  LOGICAL::exists
  INTEGER::iunit = 999
  CHARACTER(len=10)::postfix
  CHARACTER(len=20)::fname
  INTEGER, EXTERNAL::global_kpoint_index
  !
  WRITE (postfix, '("_",I0)') my_pool_id
  fname = 'max_diff.'//TRIM(postfix)//'.dat'
  INQUIRE (file=fname, exist=exists)
  IF (.NOT. exists) THEN
    OPEN (unit=iunit, file=fname)
    WRITE (iunit, '(A)') '# iks, real(max_diff), imag(max_diff)'
    CLOSE (iunit)
  END IF

  max_diff = (0.0_DP, 0.0_DP)
  CALL c_A_AH(m, A_mat, C_mat)
  DO idx = 1, m
    DO jdx = idx, m
      IF (ABS(C_mat(idx, jdx)) > ABS(max_diff)) &
        max_diff = C_mat(idx, jdx)
    END DO
  END DO

  OPEN (unit=iunit, file=fname, position='append')
  WRITE (iunit, '(I8, 2(1X, E13.5))') &
    global_kpoint_index(nkstot, iks), REAL(max_diff), AIMAG(max_diff)
  CLOSE (iunit)
END SUBROUTINE c_write_Hermite
