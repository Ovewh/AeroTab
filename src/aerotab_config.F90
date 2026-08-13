MODULE aerotab_config

   !----------------------------------------------------------------------------
   ! Configuration module for AeroTab with namelist support
   !----------------------------------------------------------------------------

   USE shr_kind_mod
   USE commondefinitions, ONLY: nmodes, originalNumberMedianRadius, originalSigma

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: aerotab_config_init, aerotab_config_print, &
             cfg_rcoag_so4n, cfg_rcoag_bcn, cfg_rcoag_ocn, &
             cfg_ismolar, cfg_ismolarh, cfg_Nnatk, &
             cfg_fcondk, cfg_fcoagk, cfg_faqk, &
             output_opts, bin_params, hygro_params, &
             input_dir, output_dir, runlog_file, &
             kcomp_list, nkcomp, &
             cfg_irelh1,  cfg_irelh2,  &
             cfg_ifombg1, cfg_ifombg2, &
             cfg_ifbcbg1, cfg_ifbcbg2, &
             cfg_ictot1,  cfg_ictot2,  &
             cfg_ictote1, cfg_ictote2, &
             cfg_ifac1,   cfg_ifac2,   &
             cfg_ifbc1,   cfg_ifbc2,   &
             cfg_ifaq1,   cfg_ifaq2,   &
             cfg_log_level,             &
             cfg_number_median_radius, cfg_sigma, &
             cfg_rad_bc_ni, cfg_rad_oc_ni, cfg_rad_du_ni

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

   ! Coagulation radii (μm)
   REAL(SHR_KIND_R8) :: cfg_rcoag_so4n = 0.025_SHR_KIND_R8
   REAL(SHR_KIND_R8) :: cfg_rcoag_bcn  = 0.025_SHR_KIND_R8
   REAL(SHR_KIND_R8) :: cfg_rcoag_ocn  = 0.06_SHR_KIND_R8

   ! Smolarkiewicz iterations
   INTEGER(SHR_KIND_IN) :: cfg_ismolar = 2
   INTEGER(SHR_KIND_IN) :: cfg_ismolarh = 3

   ! Mode partitioning (all material added to same mode)
   REAL(SHR_KIND_R8) :: cfg_Nnatk = 1.0_SHR_KIND_R8
   REAL(SHR_KIND_R8) :: cfg_fcondk = 1.0_SHR_KIND_R8
   REAL(SHR_KIND_R8) :: cfg_fcoagk = 1.0_SHR_KIND_R8
   REAL(SHR_KIND_R8) :: cfg_faqk = 1.0_SHR_KIND_R8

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

   ! Input/output paths
   CHARACTER(SHR_KIND_CL) :: input_dir = 'input/'
   CHARACTER(SHR_KIND_CL) :: output_dir = './'
   CHARACTER(SHR_KIND_CL) :: runlog_file = 'runlog.dat'

   ! Kcomp selection for background modes
   INTEGER(SHR_KIND_IN), DIMENSION(11) :: kcomp_list = [0,1,2,3,4,5,6,7,8,9,10]
   INTEGER(SHR_KIND_IN) :: nkcomp = 11

   ! Logging level (0=INFO, 1=DEBUG, 2=VERBOSE)
   INTEGER(SHR_KIND_IN) :: cfg_log_level = 1

   ! Mode size parameters — number median radius (μm) and geometric standard deviation.
   ! Defaults reproduce the values in commondefinitions / oslo_aero_share.
   ! aerotab_config_init writes these into commondefinitions%originalNumberMedianRadius/Sigma.
   REAL(SHR_KIND_R8) :: cfg_number_median_radius(0:nmodes) = &
      (/ 0.0626_SHR_KIND_R8,                                              & ! 0   background
         0.0118_SHR_KIND_R8, 0.024_SHR_KIND_R8, 0.04_SHR_KIND_R8,        & ! 1-3
         0.04_SHR_KIND_R8,   0.075_SHR_KIND_R8,                           & ! 4-5
         0.22_SHR_KIND_R8,   0.63_SHR_KIND_R8,  0.0475_SHR_KIND_R8,      & ! 6-8
         0.30_SHR_KIND_R8,   0.75_SHR_KIND_R8,                            & ! 9-10  Salter SS
         0.0118_SHR_KIND_R8, 0.024_SHR_KIND_R8, 0.04_SHR_KIND_R8,        & ! 11-13
         0.04_SHR_KIND_R8 /)                                                 ! 14

   REAL(SHR_KIND_R8) :: cfg_sigma(0:nmodes) = &
      (/ 1.60_SHR_KIND_R8,                                                & ! 0
         1.80_SHR_KIND_R8, 1.80_SHR_KIND_R8, 1.80_SHR_KIND_R8,           & ! 1-3
         1.80_SHR_KIND_R8, 1.59_SHR_KIND_R8,                              & ! 4-5
         1.59_SHR_KIND_R8, 2.00_SHR_KIND_R8, 2.10_SHR_KIND_R8,           & ! 6-8
         1.72_SHR_KIND_R8, 1.60_SHR_KIND_R8,                              & ! 9-10  Salter SS
         1.80_SHR_KIND_R8, 1.80_SHR_KIND_R8, 1.80_SHR_KIND_R8,           & ! 11-13
         1.80_SHR_KIND_R8 /)                                                 ! 14

   ! AeroCom MMPPE optics perturbation: target imaginary refractive index at
   ! the 0.55 um reference wavelength for BC, OC and dust. A negative
   ! (sentinel) value means "no override, use the input/*.inp table as-is" —
   ! the whole spectral table is then scaled uniformly so its 0.55 um value
   ! matches the requested target, preserving the table's spectral shape.
   REAL(SHR_KIND_R8) :: cfg_rad_bc_ni = -1.0_SHR_KIND_R8
   REAL(SHR_KIND_R8) :: cfg_rad_oc_ni = -1.0_SHR_KIND_R8
   REAL(SHR_KIND_R8) :: cfg_rad_du_ni = -1.0_SHR_KIND_R8

   ! Loop bounds for the look-up table index loops
   INTEGER(SHR_KIND_IN) :: cfg_irelh1  = 1,  cfg_irelh2  = 10
   INTEGER(SHR_KIND_IN) :: cfg_ifombg1 = 1,  cfg_ifombg2 = 6
   INTEGER(SHR_KIND_IN) :: cfg_ifbcbg1 = 1,  cfg_ifbcbg2 = 6
   INTEGER(SHR_KIND_IN) :: cfg_ictot1  = 1,  cfg_ictot2  = 6
   INTEGER(SHR_KIND_IN) :: cfg_ictote1 = 1,  cfg_ictote2 = 16
   INTEGER(SHR_KIND_IN) :: cfg_ifac1   = 1,  cfg_ifac2   = 6
   INTEGER(SHR_KIND_IN) :: cfg_ifbc1   = 1,  cfg_ifbc2   = 6
   INTEGER(SHR_KIND_IN) :: cfg_ifaq1   = 1,  cfg_ifaq2   = 6

   !----------------------------------------------------------------------------
   ! Namelist declarations
   !----------------------------------------------------------------------------

   NAMELIST /coagulation_params/ cfg_rcoag_so4n, cfg_rcoag_bcn, cfg_rcoag_ocn
   NAMELIST /smolarkiewicz_params/ cfg_ismolar, cfg_ismolarh
   NAMELIST /mode_partitioning/ cfg_Nnatk, cfg_fcondk, cfg_fcoagk, cfg_faqk
   NAMELIST /output_options/ output_opts
   NAMELIST /bin_parameters/ bin_params
   NAMELIST /hygroscopicity_params/ hygro_params
   NAMELIST /file_paths/ input_dir, output_dir, runlog_file
   NAMELIST /kcomp_selection/ kcomp_list, nkcomp
   NAMELIST /logging/ cfg_log_level

   NAMELIST /loop_bounds/ &
      cfg_irelh1,  cfg_irelh2,  &
      cfg_ifombg1, cfg_ifombg2, &
      cfg_ifbcbg1, cfg_ifbcbg2, &
      cfg_ictot1,  cfg_ictot2,  &
      cfg_ictote1, cfg_ictote2, &
      cfg_ifac1,   cfg_ifac2,   &
      cfg_ifbc1,   cfg_ifbc2,   &
      cfg_ifaq1,   cfg_ifaq2

   NAMELIST /mode_size_params/ cfg_number_median_radius, cfg_sigma

   NAMELIST /optics_perturbation/ cfg_rad_bc_ni, cfg_rad_oc_ni, cfg_rad_du_ni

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
      IF (file_exists) THEN
         OPEN(UNIT=nml_unit, FILE=TRIM(namelist_file), STATUS='OLD', IOSTAT=ios)
         IF (ios /= 0) THEN
            WRITE(*,*) 'Error opening namelist file: ', TRIM(namelist_file)
            STOP
         END IF

         ! Groups must appear in this order in the file (sequential read, no rewind)
         READ(UNIT=nml_unit, NML=coagulation_params,    IOSTAT=ios)
         READ(UNIT=nml_unit, NML=smolarkiewicz_params,  IOSTAT=ios)
         READ(UNIT=nml_unit, NML=mode_partitioning,     IOSTAT=ios)
         READ(UNIT=nml_unit, NML=output_options,        IOSTAT=ios)
         READ(UNIT=nml_unit, NML=bin_parameters,        IOSTAT=ios)
         READ(UNIT=nml_unit, NML=hygroscopicity_params, IOSTAT=ios)
         READ(UNIT=nml_unit, NML=mode_size_params,      IOSTAT=ios)
         READ(UNIT=nml_unit, NML=optics_perturbation,   IOSTAT=ios)
         READ(UNIT=nml_unit, NML=file_paths,            IOSTAT=ios)
         READ(UNIT=nml_unit, NML=kcomp_selection,       IOSTAT=ios)
         READ(UNIT=nml_unit, NML=loop_bounds,           IOSTAT=ios)
         READ(UNIT=nml_unit, NML=logging,               IOSTAT=ios)

         CLOSE(UNIT=nml_unit)
      ELSE
         WRITE(*,*) 'Warning: Namelist file ', TRIM(namelist_file), ' not found. Using defaults.'
      END IF

      ! Always compute derived values from current cfg state
      output_opts%itilp = 1 - output_opts%iopt
      bin_params%imax = 1 + NINT((LOG10(bin_params%rmax) - LOG10(bin_params%rmin)) / bin_params%d)
      originalNumberMedianRadius = 1.0e-6_SHR_KIND_R8 * cfg_number_median_radius
      originalSigma = cfg_sigma

   END SUBROUTINE aerotab_config_init

   !----------------------------------------------------------------------------
   ! Print current configuration
   !----------------------------------------------------------------------------
   SUBROUTINE aerotab_config_print(unit)

      INTEGER(SHR_KIND_IN), INTENT(IN), OPTIONAL :: unit

      INTEGER(SHR_KIND_IN) :: out_unit
      INTEGER(SHR_KIND_IN) :: i

      out_unit = 6  ! Default to stdout
      IF (PRESENT(unit)) out_unit = unit

      WRITE(out_unit, *) '=== AeroTab Configuration ==='
      WRITE(out_unit, *) 'Coagulation radii (μm):'
      WRITE(out_unit, *) '  SO4 = ', cfg_rcoag_so4n
      WRITE(out_unit, *) '  BC = ', cfg_rcoag_bcn
      WRITE(out_unit, *) '  OC = ', cfg_rcoag_ocn

      WRITE(out_unit, *) 'Smolarkiewicz iterations:'
      WRITE(out_unit, *) '  ismolar = ', cfg_ismolar
      WRITE(out_unit, *) '  ismolarh = ', cfg_ismolarh

      WRITE(out_unit, *) 'Mode partitioning:'
      WRITE(out_unit, *) '  Nnatk = ', cfg_Nnatk
      WRITE(out_unit, *) '  fcondk = ', cfg_fcondk
      WRITE(out_unit, *) '  fcoagk = ', cfg_fcoagk
      WRITE(out_unit, *) '  faqk = ', cfg_faqk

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

      WRITE(out_unit, *) 'Input/output paths:'
      WRITE(out_unit, *) '  input_dir = ', TRIM(input_dir)
      WRITE(out_unit, *) '  output_dir = ', TRIM(output_dir)
      WRITE(out_unit, *) '  runlog_file = ', TRIM(runlog_file)
      WRITE(out_unit, *) 'Kcomp selection:'
      WRITE(out_unit, '(A,I0)') '  nkcomp = ', nkcomp
      WRITE(out_unit, '(A)') '  kcomp_list = '
      WRITE(out_unit, '(11I4)') (kcomp_list(i), i = 1, nkcomp)

      WRITE(out_unit, *) 'Loop bounds:'
      WRITE(out_unit, *) '  irelh:  ', cfg_irelh1,  ' -', cfg_irelh2
      WRITE(out_unit, *) '  ifombg: ', cfg_ifombg1, ' -', cfg_ifombg2
      WRITE(out_unit, *) '  ifbcbg: ', cfg_ifbcbg1, ' -', cfg_ifbcbg2
      WRITE(out_unit, *) '  ictot:  ', cfg_ictot1,  ' -', cfg_ictot2
      WRITE(out_unit, *) '  ictote: ', cfg_ictote1, ' -', cfg_ictote2
      WRITE(out_unit, *) '  ifac:   ', cfg_ifac1,   ' -', cfg_ifac2
      WRITE(out_unit, *) '  ifbc:   ', cfg_ifbc1,   ' -', cfg_ifbc2
      WRITE(out_unit, *) '  ifaq:   ', cfg_ifaq1,   ' -', cfg_ifaq2

      WRITE(out_unit, *) 'AeroCom MMPPE optics perturbation (0.55 um target ni, <0 = table default):'
      WRITE(out_unit, *) '  rad_bc_ni = ', cfg_rad_bc_ni
      WRITE(out_unit, *) '  rad_oc_ni = ', cfg_rad_oc_ni
      WRITE(out_unit, *) '  rad_du_ni = ', cfg_rad_du_ni

      WRITE(out_unit, *) 'Log level: ', cfg_log_level

      WRITE(out_unit, *) 'Mode size parameters (r in μm, σ dimensionless):'
      WRITE(out_unit, '(A4,2A14)') 'kcomp', 'r_n (μm)', 'sigma'
      DO i = 0, nmodes
         WRITE(out_unit, '(I4,2F14.6)') i, cfg_number_median_radius(i), cfg_sigma(i)
      END DO

   END SUBROUTINE aerotab_config_print

END MODULE aerotab_config