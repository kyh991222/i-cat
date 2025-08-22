PROGRAM i_print_qe
  USE cell_base, ONLY: a
  IMPLICIT NONE
  CALL e_env("i_print_qe")
  CALL i_pq_init()
  CALL i_pq_main()
  CALL e_fin('i_print_qe')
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
    NAMELIST /i_print_qe/ prefix, outdir
    !
    CALL e_open_stdin()
    IF (ionode) READ (qestdin, i_print_qe, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'icat_berry')
    CALL e_close_stdin()
    !
    CALL mp_bcast(prefix, ionode_id, intra_image_comm)
    CALL mp_bcast(outdir, ionode_id, intra_image_comm)
    tmp_dir = trimcheck(outdir)
    prefix_ = TRIM(prefix)
    !
    wfc_is_collected = .TRUE.
    CALL read_file_new(wfc_is_collected)
  END SUBROUTINE i_pq_init
  ! ================================================== !
  SUBROUTINE i_pq_main()
    USE cell_base, ONLY: a
    USE io_global, ONLY: ionode, stdout
    WRITE (stdout, *) a
  END SUBROUTINE i_pq_main
END PROGRAM i_print_qe
