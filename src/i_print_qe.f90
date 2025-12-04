PROGRAM i_print_qe
  USE cell_base, ONLY: a
  IMPLICIT NONE
  CHARACTER(LEN=*), PARAMETER::m_ver = "v0.3.0.4"
  CHARACTER(LEN=*), PARAMETER::VERSION = "v0.10.0.1"
  CALL e_env("i_print_qe", m_ver, VERSION)
  CALL i_pq_init()
  CALL e_init("ICAT print QE info")
  CALL i_pq_main()
  CALL e_stop('i_print_qe', __DATE__, __TIME__)
CONTAINS
  SUBROUTINE i_pq_init()
    USE mp_images, ONLY: intra_image_comm
    USE io_global, ONLY: ionode, qestdin
    USE read_namelists_module, ONLY: check_namelist_read
    USE e_io_input, ONLY: prefix, outdir, &
                          e_open_input, e_close_input, &
                          e_io_bcast, e_read_qe
    INTEGER::ios = 0
    LOGICAL::wfc_is_collected
    CHARACTER(LEN=256), EXTERNAL :: trimcheck
    NAMELIST /icat_print_qe/ prefix, outdir
    !
    CALL e_open_input()
    IF (ionode) READ (qestdin, icat_print_qe, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'icat_print_qe')
    CALL e_close_input()
    !
    CALL e_io_bcast(intra_image_comm)
    CALL e_read_qe(0)
  END SUBROUTINE i_pq_init
  ! ================================================== !
  SUBROUTINE i_pq_main()
    USE fft_base, ONLY: dffts
    USE io_global, ONLY: ionode, stdout
    WRITE (stdout, *) "FFT grid size (smooth)"
    WRITE (stdout, *) "- dffts%nnr: ", dffts%nnr
    WRITE (stdout, *) "- dffts%nr1*dffts%nr2*dffts%nr3: ", &
      dffts%nr1*dffts%nr2*dffts%nr3
    WRITE (stdout, *) "- dffts%nr1x*dffts%my_nr2p*dffts%my_nr3p: ", &
      dffts%nr1x*dffts%my_nr2p*dffts%my_nr3p
  END SUBROUTINE i_pq_main
END PROGRAM i_print_qe
