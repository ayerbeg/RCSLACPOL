*******************************************************************************
* Added for the RCSLACPOL Fortran package (2026-12). Not part of the original code.
*
* rcslacpol.f declares the functions DATE and CLOCK_ (EXTERNAL DATE) but never
* calls them; they came from a system library on the original machines. These
* empty versions only satisfy the linker.
*******************************************************************************
      CHARACTER*8 FUNCTION DATE()
      DATE = '        '
      END

      CHARACTER*8 FUNCTION CLOCK_()
      CLOCK_ = '        '
      END
