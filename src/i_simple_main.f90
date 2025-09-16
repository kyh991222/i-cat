PROGRAM i_simple
  USE kinds, ONLY: DP
  USE io_files, ONLY: stdout
  USE e_wvfct, ONLY: nbnd, nks, npwx, npol, evc
  USE i_simple_vars, ONLY: i_simple_init, i_simple_setup, &
                           i_simple_fin, i_simple_end_clock
  IMPLICIT NONE
  INTEGER::iks
  COMPLEX(DP), ALLOCATABLE::O_psi(:, :) !< (G,n) O_a|c_nk(G)> (O: Operator)
  COMPLEX(DP), ALLOCATABLE::O_mat(:) !< (n,m) <nk|O_a|mk>

  !> init
  CALL e_env("i_simple")
  CALL i_simple_init()
  CALL e_init()
  CALL i_simple_setup()
  FLUSH (stdout)

  !> calc
  ALLOCATE (O_psi(npwx*npol, nbnd))
  ALLOCATE (O_mat(nbnd))
  CALL i_simple_calc_init()

  DO iks = 1, nks
    CALL iks_start(iks, 'i_simple')
    CALL i_simple_calc_body(O_psi, O_mat, iks)

  END DO
  CALL print_iks(nks, 'i_simple')

  CALL i_simple_calc_fin()

  !> end
  CALL i_simple_fin()
  CALL i_fin()
  CALL i_simple_end_clock()
  CALL e_fin("i_simple", __DATE__, __TIME__)
  STOP

9999 FORMAT(5X, "k-points: ", I7, " / ", I7, " (Elapsed: ", F10.1, " secs)")
END PROGRAM i_simple
