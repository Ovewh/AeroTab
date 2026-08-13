MODULE aerotab_logging

   ! Timestamped log file with level-gated writes.
   !
   ! Usage:
   !   set  log_level = cfg_log_level   (after reading namelist)
   !   call log_open()                  (opens AeroTab.YYYYMMDD_HHMMSS.log)
   !   call log_write(level, loc, msg)  (string messages)
   !   if (log_level >= LOG_DEBUG) write(log_unit, fmt) ...  (numeric guard blocks)
   !   call log_close()

   USE shr_kind_mod, only: SHR_KIND_IN

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: log_unit, log_level, log_filename
   PUBLIC :: LOG_INFO, LOG_DEBUG, LOG_VERBOSE
   PUBLIC :: log_open, log_close, log_write

   integer(SHR_KIND_IN), parameter :: LOG_INFO    = 0
   integer(SHR_KIND_IN), parameter :: LOG_DEBUG   = 1
   integer(SHR_KIND_IN), parameter :: LOG_VERBOSE = 2

   integer(SHR_KIND_IN), parameter :: log_unit = 20

   integer(SHR_KIND_IN) :: log_level    = LOG_DEBUG
   character(len=40)    :: log_filename = ''

CONTAINS

   SUBROUTINE log_open()
      character(len=8)     :: date
      character(len=10)    :: time_str
      integer(SHR_KIND_IN) :: ios

      call date_and_time(date=date, time=time_str)
      log_filename = 'AeroTab.' // date // '_' // time_str(1:6) // '.log'

      OPEN(UNIT=log_unit, FILE=TRIM(log_filename), STATUS='REPLACE', IOSTAT=ios)
      IF (ios /= 0) THEN
         write(*,'(2A)') 'Error: could not open log file: ', TRIM(log_filename)
         STOP
      END IF

      write(log_unit,'(2A)') 'AeroTab log: ', TRIM(log_filename)
      write(log_unit,'(A)')  repeat('-', 72)
   END SUBROUTINE log_open

   SUBROUTINE log_close()
      write(log_unit,'(A)') repeat('-', 72)
      write(log_unit,'(A)') 'Run complete.'
      CLOSE(UNIT=log_unit)
   END SUBROUTINE log_close

   ! Write a level-gated string message: [LEVEL] (location) message
   SUBROUTINE log_write(level, location, message)
      integer(SHR_KIND_IN), intent(in) :: level
      character(len=*),     intent(in) :: location, message
      character(len=7)                 :: prefix

      if (level > log_level) return
      select case (level)
         case (LOG_INFO);    prefix = '[INFO ]'
         case (LOG_DEBUG);   prefix = '[DEBUG]'
         case (LOG_VERBOSE); prefix = '[VERB ]'
         case default;       prefix = '[?????]'
      end select
      !$OMP CRITICAL (aerotab_log)
      write(log_unit,'(A," (",A,") ",A)') prefix, trim(location), trim(message)
      !$OMP END CRITICAL (aerotab_log)
   END SUBROUTINE log_write

END MODULE aerotab_logging
