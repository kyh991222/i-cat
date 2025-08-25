SUBROUTINE e_init()
  USE check_stop, ONLY: check_stop_init
  USE io_global, ONLY: stdout
  IMPLICIT NONE
  CALL check_stop_init()
  CALL setup()
  ! print QE & PW informations
  CALL e_summary()
  CALL memory_report()
  CALL print_ks_energies()
  WRITE (stdout, *)
  WRITE (stdout, '(5X,"==================================================")')
  WRITE (stdout, '(5X,"                    ICAT output                   ")')
  WRITE (stdout, '(5X,"==================================================")')
  CALL stop_clock('init')
  CALL start_clock('calculation')
CONTAINS
  SUBROUTINE e_summary()
    USE io_files, ONLY: stdout
    USE control_flags, ONLY: iverbosity
    USE klist, ONLY: nkstot, lgauss, smearing, degauss, ltetra, wk, xk
    USE cell_base, ONLY: celldm, at, bg
    USE lsda_mod, ONLY: lsda
    INTEGER::nks_, iks, i, ipol, apol
    ! ... and here more detailed information. Description of the unit cell
    !
    WRITE (stdout, '(/2(3X,3(2X,"celldm(",I1,")=",F11.6),/))') &
      (i, celldm(i), i=1, 6)
    !
    WRITE (stdout, '(5X, &
         &     "crystal axes: (cart. coord. in units of alat)",/, &
         &       3(15x,"a(",i1,") = (",3f11.6," )  ",/ ) )') (apol, &
         (at(ipol, apol), ipol=1, 3), apol=1, 3)
    !
    WRITE (stdout, '(5x, &
         &   "reciprocal axes: (cart. coord. in units 2 pi/alat)",/, &
         &            3(15x,"b(",i1,") = (",3f10.6," )  ",/ ) )') (apol,&
         &  (bg(ipol, apol), ipol=1, 3), apol=1, 3)
    IF (lsda) THEN
      !
      ! ... LSDA case: do not print replicated k-points
      !
      nks_ = nkstot/2
    ELSE
      nks_ = nkstot
    END IF
    !
    IF (lgauss) THEN
      WRITE (stdout, '(/5x,"number of k points=", i6, 2x, &
           &             a," smearing, width (Ry)=",f8.4)') &
           &             nks_, TRIM(smearing), degauss
    ELSE IF (ltetra) THEN
      WRITE (stdout, '(/5x,"number of k points=",i6, &
           &        " (tetrahedron method)")') nks_
    ELSE
      WRITE (stdout, '(/5x,"number of k points=",i6)') nks_
    END IF
    !
    IF (iverbosity > 0 .OR. nks_ < 100) THEN
      WRITE (stdout, '(23x,"cart. coord. in units 2pi/alat")')
      DO iks = 1, nks_
        WRITE (stdout, '(8x,"k(",i5,") = (",3f12.7,"), wk =",f12.7)') iks, &
          (xk(ipol, iks), ipol=1, 3), wk(iks)
      END DO
    ELSE
      WRITE (stdout, '(/5x,a)') &
        "Number of k-points >= 100: set verbosity='high' to print them."
    END IF
  END SUBROUTINE e_summary
END SUBROUTINE e_init
