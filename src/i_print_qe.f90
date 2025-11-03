PROGRAM i_print_qe
  USE cell_base, ONLY: a
  IMPLICIT NONE
  CALL e_env("i_print_qe")
  CALL i_pq_init()
  CALL e_init("ICAT print QE info")
  CALL i_pq_main()
  CALL e_stop('i_print_qe', __DATE__, __TIME__)
CONTAINS
  SUBROUTINE i_pq_init()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_global, ONLY: ionode, ionode_id, qestdin
    USE io_files, ONLY: prefix_ => prefix, tmp_dir
    USE input_parameters, ONLY: prefix, outdir
    USE read_namelists_module, ONLY: check_namelist_read
    INTEGER::ios = 0
    LOGICAL::wfc_is_collected
    CHARACTER(LEN=256), EXTERNAL :: trimcheck
    NAMELIST /icat_print_qe/ prefix, outdir
    !
    CALL e_open_stdin()
    IF (ionode) READ (qestdin, icat_print_qe, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'icat_print_qe')
    CALL e_close_stdin()
    !
    CALL mp_bcast(prefix, ionode_id, intra_image_comm)
    CALL mp_bcast(outdir, ionode_id, intra_image_comm)
    tmp_dir = trimcheck(outdir)
    prefix_ = TRIM(prefix)
    !
    CALL i_read_file_qe()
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
