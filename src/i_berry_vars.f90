MODULE i_berry_vars
  USE kinds, ONLY: DP
  IMPLICIT NONE
  PUBLIC
  REAL(DP)::eps = 1.0D-4
  REAL(DP)::eta = 1.0D-12
  REAL(DP)::E_fermi = 0
  REAL(DP), ALLOCATABLE::berry_kc(:, :) !< Omega_c(k)
CONTAINS
  SUBROUTINE i_berry_init()
    USE constants, ONLY: RYTOEV
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: prefix_ => prefix, tmp_dir
    USE io_global, ONLY: ionode, ionode_id, qestdin
    USE input_parameters, ONLY: prefix, outdir
    USE read_namelists_module, ONLY: check_namelist_read
    USE ener, ONLY: ef
    USE e_wvfct, ONLY: nks
    INTEGER::ios = 0
    CHARACTER(LEN=256), EXTERNAL :: trimcheck
    NAMELIST /icat_berry/ prefix, outdir, eta, E_fermi
    ! read
    CALL e_open_stdin()
    IF (ionode) READ (qestdin, icat_berry, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'icat_berry')
    CALL e_close_stdin()
    ! bcast
    CALL mp_bcast(prefix, ionode_id, intra_image_comm)
    CALL mp_bcast(outdir, ionode_id, intra_image_comm)
    CALL mp_bcast(eta, ionode_id, intra_image_comm)
    CALL mp_bcast(E_fermi, ionode_id, intra_image_comm)
    !
    tmp_dir = trimcheck(outdir)
    prefix_ = TRIM(prefix)
    ! read file
    CALL read_file()
    ! setup
    ALLOCATE (berry_kc(nks, 3))
    berry_kc = 0.0_DP
    ! convert eV to Ry
    E_fermi = E_fermi/RYTOEV
    eta = eta/RYTOEV
  END SUBROUTINE i_berry_init
  !
  SUBROUTINE i_berry_fin()
    USE constants, ONLY: BOHR_RADIUS_ANGS
    USE i_const, ONLY: m_inv
    USE klist, ONLY: xk
    USE e_wvfct, ONLY: nks
    INTEGER::iks
    REAL(DP)::conversion_factor
    !
    INTEGER::iuBerry = 204
    CHARACTER(LEN=*), PARAMETER::fnBerry = 'berry.dat'
    !
1999 FORMAT("# iks", 6(',', A13))
2000 FORMAT(1X, I4, 1X, 6(E13.6, 1X))
    !
    conversion_factor = (m_inv*BOHR_RADIUS_ANGS)**2
    berry_kc = berry_kc*conversion_factor
    OPEN (iuBerry, file=fnBerry)
    WRITE (iuBerry, 1999) "kx", "ky", "kz", "Omega_x", "Omega_y", "Omega_z"
    DO iks = 1, nks
      WRITE (iuBerry, 2000) iks, xk(1:3, iks), berry_kc(iks, 1:3)
    END DO
    CLOSE (iuBerry)
    ! deallocate
    DEALLOCATE (berry_kc)
  END SUBROUTINE i_berry_fin
END MODULE i_berry_vars
