PROGRAM i_simple
  USE kinds, ONLY: DP
  USE io_files, ONLY: stdout, ionode
  USE lsda_mod, ONLY: lsda
  USE wvfct, ONLY: et
  USE e_wvfct, ONLY: nbnd, nks, npwx, npol, evc
  USE i_simple_vars, ONLY: i_simple_init, i_simple_setup, &
                           i_simple_fin, i_simple_end_clock, &
                           E_fermi, degauss, simple_spin
  USE wvfct, ONLY: wg_ => wg
  IMPLICIT NONE
  REAL(DP), EXTERNAL::get_clock
  INTEGER::iks, apol, ibnd
  COMPLEX(DP), ALLOCATABLE::O_psi(:, :) !< (G,n) O_a|c_nk(G)> (O: Operator)
  COMPLEX(DP), ALLOCATABLE::O_mat(:) !< (n,m) <nk|O_a|mk>
  REAL(DP)::wg
  REAL(DP), EXTERNAL::wgauss

  !> init
  CALL e_env("i_simple")
  CALL i_simple_init()
  CALL e_init()
  CALL i_simple_setup()
  FLUSH (stdout)

  !> calc
  ALLOCATE (O_psi(npwx*npol, nbnd))
  ALLOCATE (O_mat(nbnd))
  DO iks = 1, nks
    CALL iks_start(iks, 'i_simple')

    !... Spin
    DO apol = 1, 3
      IF (lsda .AND. apol /= 3) CYCLE
      CALL i_spsi(evc, O_psi, apol, iks)
      CALL i_observ_diag(evc, O_psi, O_mat)

      DO ibnd = 1, nbnd
        ! wg = wgauss((et(ibnd, iks) - E_fermi)*degauss, -99)
        wg = wg_(ibnd, iks)
        simple_spin(apol) = simple_spin(apol) + wg*DBLE(O_mat(ibnd))
      END DO
    END DO
  END DO
  CALL print_iks(nks, 'i_simple')

  !> end
  CALL i_simple_fin()
  CALL i_fin()
  CALL i_simple_end_clock()
  CALL e_fin("i_simple", __DATE__, __TIME__)
  STOP

9999 FORMAT(5X, "k-points: ", I7, " / ", I7, " (Elapsed: ", F10.1, " secs)")
CONTAINS

END PROGRAM i_simple
