*******************************************************************************
      SUBROUTINE OPENDATA(IUNIT, NAME)
*******************************************************************************
* Added for the RCSLACPOL Fortran package (2026-12). Not part of the original code.
*
* Opens the data table NAME on unit IUNIT for reading (STATUS='OLD'). It replaces
* the OPEN statements of the original routines, which read every table from the
* working directory. The table is searched for in this order:
*   1. the folder named by the environment variable RCSLACPOL_DATA, if it is set;
*   2. the working directory, if NAME exists there (the original behaviour);
*   3. the data folder of the package, DEFDIR, written into datadir.inc by make.
* Stops with a message if the table cannot be opened.
*******************************************************************************
      IMPLICIT NONE
      INTEGER IUNIT
      CHARACTER*(*) NAME
      INCLUDE 'datadir.inc'
      CHARACTER*1024 DIR, PATH
      INTEGER L, ISTAT
      LOGICAL THERE

      CALL GET_ENVIRONMENT_VARIABLE('RCSLACPOL_DATA', DIR, L, ISTAT)
      IF (ISTAT.EQ.0 .AND. L.GT.0) THEN
         PATH = DIR(1:L)//'/'//NAME
      ELSE
         INQUIRE(FILE=NAME, EXIST=THERE)
         IF (THERE) THEN
            PATH = NAME
         ELSE
            PATH = DEFDIR//'/'//NAME
         ENDIF
      ENDIF

      OPEN(UNIT=IUNIT, FILE=PATH, STATUS='OLD', ERR=900)
      RETURN

  900 WRITE(6,*) ' ***** ERROR: cannot open the data table ', TRIM(PATH)
      WRITE(6,*) '       Set RCSLACPOL_DATA to the folder with the tables.'
      STOP 1
      END
