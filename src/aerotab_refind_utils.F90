MODULE aerotab_refind_utils

   !----------------------------------------------------------------------------
   ! Shared helpers for reading spectral (lambda, nr, ni) refractive index
   ! tables and for calibrating an MMPPE-style absolute perturbation against
   ! a table's own value at a reference wavelength.
   !----------------------------------------------------------------------------

   USE shr_kind_mod, ONLY: SHR_KIND_R8, SHR_KIND_IN

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: table_lookup, ni_scale_factor

CONTAINS

   ! Linear bracket-search interpolation of a tabulated (lambda, nr, ni)
   ! refractive index file to a target wavelength. Same interpolation and
   ! 5-line header skip as used inline in tabrefind.f90.
   FUNCTION table_lookup(fname, lambda) RESULT(cref_val)

      CHARACTER(*), INTENT(IN) :: fname
      REAL(SHR_KIND_R8), INTENT(IN) :: lambda
      COMPLEX :: cref_val

      INTEGER(SHR_KIND_IN) :: iunit
      REAL(SHR_KIND_R8) :: lam, nr, ni, lamg, nrg, nig

      lamg = 0.0_SHR_KIND_R8
      nrg  = 0.0_SHR_KIND_R8
      nig  = 0.0_SHR_KIND_R8

      OPEN(NEWUNIT=iunit, FILE=TRIM(fname), STATUS='OLD')
      READ(iunit,*)
      READ(iunit,*)
      READ(iunit,*)
      READ(iunit,*)
      READ(iunit,*)
      DO
         READ(iunit,*) lam, nr, ni
         IF (lam > lambda) THEN
            cref_val = (1e0,0e0)*(lambda*(nr-nrg)+(nrg*lam-nr*lamg))/(lam-lamg) &
                     - (0e0,1e0)*(lambda*(ni-nig)+(nig*lam-ni*lamg))/(lam-lamg)
            EXIT
         ELSE
            lamg = lam
            nrg  = nr
            nig  = ni
         END IF
      END DO
      CLOSE(iunit)

   END FUNCTION table_lookup

   ! Scale factor that forces a table's reference-wavelength ni to match
   ! target_ni, for uniform application across the whole spectral table.
   ! target_ni < 0 is the "no override" sentinel and returns 1.0.
   PURE FUNCTION ni_scale_factor(ni_ref, target_ni) RESULT(scale)

      REAL(SHR_KIND_R8), INTENT(IN) :: ni_ref, target_ni
      REAL(SHR_KIND_R8) :: scale

      IF (target_ni < 0.0_SHR_KIND_R8) THEN
         scale = 1.0_SHR_KIND_R8
      ELSE
         scale = target_ni / ni_ref
      END IF

   END FUNCTION ni_scale_factor

END MODULE aerotab_refind_utils
