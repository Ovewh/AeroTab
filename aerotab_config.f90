# 1 "aerotab_config.F90"
# 1 "<built-in>"
# 1 "<command-line>"
# 1 "aerotab_config.F90"
MODULE aerotab_config

   !----------------------------------------------------------------------------
   ! Configuration module for AeroTab with namelist support
   !----------------------------------------------------------------------------

   USE shr_kind_mod

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: aerotab_config_init, aerotab_config_print

   !----------------------------------------------------------------------------
   ! Derived types for complex configurations
   !----------------------------------------------------------------------------

   TYPE :: hygro_params_type
      REAL(SHR_KIND_R8) :: xa     ! Hygroscopicity for ammonium sulfate
      REAL(SHR_KIND_R8) :: rhca   ! Crystallization point
      REAL(SHR_KIND_R8) :: rhda   ! Deliquescence point
      REAL(SHR_KIND_R8) :: xbc    ! Hygroscopicity for BC
      REAL(SHR_KIND_R8) :: xdst   ! Hygroscopicity for dust
      REAL(SHR_KIND_R8) :: xoc    ! Hygroscopicity for OC
   END TYPE hygro_params_type

   TYPE :: bin_params_type
      REAL(SHR_KIND_R8) :: d      ! Bin size in log(r) space
      INTEGER(SHR_KIND_IN) :: imax ! Maximum bin index
      REAL(SHR_KIND_R8) :: rmin   ! Minimum radius (μm)
      REAL(SHR_KIND_R8) :: rmax   ! Maximum radius (μm)
      REAL(SHR_KIND_R8) :: rhow   ! Water density (kg/m³)
      REAL(SHR_KIND_R8) :: rhosv  ! H₂SO₄ density (kg/m³)
   END TYPE bin_params_type

   TYPE :: output_options_type
      INTEGER(SHR_KIND_IN) :: iopt     ! 1=optics tables, 0=size distributions
      INTEGER(SHR_KIND_IN) :: itilp    ! Lognormal mode fitting
      INTEGER(SHR_KIND_IN) :: ib       ! Spectral bands (29, 31, or 19)
      LOGICAL :: light                 ! Use light version
      LOGICAL :: extradiag             ! Extra diagnostics
   END TYPE output_options_type

   !----------------------------------------------------------------------------
   ! Namelist variables
   !----------------------------------------------------------------------------

   ! Physical constants (already in shr_kind_mod, but keep for reference)
   REAL(SHR_KIND_R8) :: config_pi = SHR_CONST_PI
   REAL(SHR_KIND_R8) :: config_e  = SHR_CONST_E
   REAL(SHR_KIND_R8) :: config_eps = SHR_CONST_EPS

   ! Coagulation radii (μm)
   REAL(SHR_KIND_R8) :: rcoag_so4n = 0.025_SHR_KIND_R8
   REAL(SHR_KIND_R8) :: rcoag_bcn  = 0.025_SHR_KIND_R8
   REAL(SHR_KIND_R8) :: rcoag_ocn  = 0.06_SHR_KIND_R8

   ! Smolarkiewicz iterations
   INTEGER(SHR_KIND_IN) :: ismolar = 2
   INTEGER(SHR_KIND_IN) :: ismolarh = 3

   ! Mode partitioning (all material added to same mode)
   REAL(SHR_KIND_R8) :: Nnatk = 1.0_SHR_KIND_R8
   REAL(SHR_KIND_R8) :: fcondk = 1.0_SHR_KIND_R8
   REAL(SHR_KIND_R8) :: fcoagk = 1.0_SHR_KIND_R8
   REAL(SHR_KIND_R8) :: faqk = 1.0_SHR_KIND_R8

   ! Output options
   TYPE(output_options_type) :: output_opts = output_options_type( &
      iopt = 1, &
      itilp = 0, &  ! Will be set to 1-iopt
      ib = 31, &
      light = .FALSE., &
      extradiag = .FALSE. &
   )

   ! Bin parameters
   TYPE(bin_params_type) :: bin_params = bin_params_type( &
      d = 0.1_SHR_KIND_R8, &
      imax = 44, &  ! 1+nint(4.3/d)
      rmin = 0.001_SHR_KIND_R8, &
      rmax = 20.0_SHR_KIND_R8, &
      rhow = 1.0e3_SHR_KIND_R8, &
      rhosv = 1841.0_SHR_KIND_R8 &
   )

   ! Hygroscopicity parameters
   TYPE(hygro_params_type) :: hygro_params = hygro_params_type( &
      xa = 0.507_SHR_KIND_R8, &
      rhca = 0.37_SHR_KIND_R8, &
      rhda = 0.80_SHR_KIND_R8, &
      xbc = 5.0e-7_SHR_KIND_R8, &
      xdst = 0.0693_SHR_KIND_R8, &
      xoc = 0.14_SHR_KIND_R8 &
   )

   ! File paths
   CHARACTER(SHR_KIND_CL) :: output_dir = './'
   CHARACTER(SHR_KIND_CL) :: runlog_file = 'runlog.dat'

   !----------------------------------------------------------------------------
   ! Namelist declarations
   !----------------------------------------------------------------------------

   NAMELIST /physical_constants/ config_pi, config_e, config_eps
   NAMELIST /coagulation_params/ rcoag_so4n, rcoag_bcn, rcoag_ocn
   NAMELIST /smolarkiewicz_params/ ismolar, ismolarh
   NAMELIST /mode_partitioning/ Nnatk, fcondk, fcoagk, faqk
   NAMELIST /output_options/ output_opts
   NAMELIST /bin_parameters/ bin_params
   NAMELIST /hygroscopicity_params/ hygro_params
   NAMELIST /file_paths/ output_dir, runlog_file

CONTAINS

   !----------------------------------------------------------------------------
   ! Initialize configuration from namelist file
   !----------------------------------------------------------------------------
   SUBROUTINE aerotab_config_init(namelist_file, unit)

      CHARACTER(*), INTENT(IN) :: namelist_file
      INTEGER(SHR_KIND_IN), INTENT(IN), OPTIONAL :: unit

      INTEGER(SHR_KIND_IN) :: nml_unit, ios
      LOGICAL :: file_exists

      nml_unit = 10
      IF (PRESENT(unit)) nml_unit = unit

      INQUIRE(FILE=TRIM(namelist_file), EXIST=file_exists)
      IF (.NOT. file_exists) THEN
         WRITE(*,*) 'Warning: Namelist file ', TRIM(namelist_file), ' not found. Using defaults.'
         RETURN
      END IF

      OPEN(UNIT=nml_unit, FILE=TRIM(namelist_file), STATUS='OLD', IOSTAT=ios)
      IF (ios /= 0) THEN
         WRITE(*,*) 'Error opening namelist file: ', TRIM(namelist_file)
         STOP
      END IF

      ! Read namelists
      READ(UNIT=nml_unit, NML=physical_constants, IOSTAT=ios)
      READ(UNIT=nml_unit, NML=coagulation_params, IOSTAT=ios)
      READ(UNIT=nml_unit, NML=smolarkiewicz_params, IOSTAT=ios)
      READ(UNIT=nml_unit, NML=mode_partitioning, IOSTAT=ios)
      READ(UNIT=nml_unit, NML=output_options, IOSTAT=ios)
      READ(UNIT=nml_unit, NML=bin_parameters, IOSTAT=ios)
      READ(UNIT=nml_unit, NML=hygroscopicity_params, IOSTAT=ios)
      READ(UNIT=nml_unit, NML=file_paths, IOSTAT=ios)

      CLOSE(UNIT=nml_unit)

      ! Set derived values
      output_opts%itilp = 1 - output_opts%iopt
      bin_params%imax = 1 + NINT((LOG10(bin_params%rmax) - LOG10(bin_params%rmin)) / bin_params%d)

   END SUBROUTINE aerotab_config_init

   !----------------------------------------------------------------------------
   ! Print current configuration
   !----------------------------------------------------------------------------
   SUBROUTINE aerotab_config_print(unit)

      INTEGER(SHR_KIND_IN), INTENT(IN), OPTIONAL :: unit

      INTEGER(SHR_KIND_IN) :: out_unit

      out_unit = 6  ! Default to stdout
      IF (PRESENT(unit)) out_unit = unit

      WRITE(out_unit, *) '=== AeroTab Configuration ==='
      WRITE(out_unit, *) 'Physical constants:'
      WRITE(out_unit, *) '  pi = ', config_pi
      WRITE(out_unit, *) '  e = ', config_e
      WRITE(out_unit, *) '  eps = ', config_eps

      WRITE(out_unit, *) 'Coagulation radii (μm):'
      WRITE(out_unit, *) '  SO4 = ', rcoag_so4n
      WRITE(out_unit, *) '  BC = ', rcoag_bcn
      WRITE(out_unit, *) '  OC = ', rcoag_ocn

      WRITE(out_unit, *) 'Smolarkiewicz iterations:'
      WRITE(out_unit, *) '  ismolar = ', ismolar
      WRITE(out_unit, *) '  ismolarh = ', ismolarh

      WRITE(out_unit, *) 'Mode partitioning:'
      WRITE(out_unit, *) '  Nnatk = ', Nnatk
      WRITE(out_unit, *) '  fcondk = ', fcondk
      WRITE(out_unit, *) '  fcoagk = ', fcoagk
      WRITE(out_unit, *) '  faqk = ', faqk

      WRITE(out_unit, *) 'Output options:'
      WRITE(out_unit, *) '  iopt = ', output_opts%iopt
      WRITE(out_unit, *) '  itilp = ', output_opts%itilp
      WRITE(out_unit, *) '  ib = ', output_opts%ib
      WRITE(out_unit, *) '  light = ', output_opts%light
      WRITE(out_unit, *) '  extradiag = ', output_opts%extradiag

      WRITE(out_unit, *) 'Bin parameters:'
      WRITE(out_unit, *) '  d = ', bin_params%d
      WRITE(out_unit, *) '  imax = ', bin_params%imax
      WRITE(out_unit, *) '  rmin = ', bin_params%rmin
      WRITE(out_unit, *) '  rmax = ', bin_params%rmax
      WRITE(out_unit, *) '  rhow = ', bin_params%rhow
      WRITE(out_unit, *) '  rhosv = ', bin_params%rhosv

      WRITE(out_unit, *) 'Hygroscopicity parameters:'
      WRITE(out_unit, *) '  xa = ', hygro_params%xa
      WRITE(out_unit, *) '  rhca = ', hygro_params%rhca
      WRITE(out_unit, *) '  rhda = ', hygro_params%rhda
      WRITE(out_unit, *) '  xbc = ', hygro_params%xbc
      WRITE(out_unit, *) '  xdst = ', hygro_params%xdst
      WRITE(out_unit, *) '  xoc = ', hygro_params%xoc

      WRITE(out_unit, *) 'File paths:'
      WRITE(out_unit, *) '  output_dir = ', TRIM(output_dir)
      WRITE(out_unit, *) '  runlog_file = ', TRIM(runlog_file)

   END SUBROUTINE aerotab_config_print

END MODULE aerotab_config
