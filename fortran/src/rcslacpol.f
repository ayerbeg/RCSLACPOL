       PROGRAM RCSLACPOL
*******************************************************************************
* This is the main calling program for calculating radiative corrections
* for SLAC experiments E142, E143, E154, E155 and JLab HallB Experiments EG1A,
* EG1B,
*
* 1/93, LMS.
*
* 11/97 FRW  added code to allow specification of input file on the
*            command line as an alternative to the default
*            rcslacpol.file    this makes multiple invocations easier
* 10/99 FRW  added switch HiPres to change output from standard to brief
*            with extra digits (used to be seperate version of code)
*            also added some basic file I/O error information
* 4/2000 FRW first Linux version
*            removed numerous calls to intrinsic functions
*******************************************************************************

       IMPLICIT NONE
       INCLUDE 'radcon.inc'
       INCLUDE 'radvarfix.inc'
       INCLUDE 'instruct.inc'
       INCLUDE 'prinplot.inc'
 
       LOGICAL EXTERNAL, HiPres
       INTEGER IP, NPTS, I, IPLOT, IQ, IW, IT, ITAIL, NEXT,
     >         LEN1, LEN2, LEN3, IS, TMOD
       REAL*8 ENERGY,Z, EINT, SANSWER, TA, Q2OUT, ERC, 
     >        EPRC, THRC, ANSWER, SIGMAR, SIGMARNEW, MULT, 
     >        XCUTRC, W2BIN, TB

       CHARACTER*40 InputFile, InFile, OutFile
       CHARACTER*40 FILENAME1, FILENAME2, FILENAME3
       CHARACTER*8 TARGETS(5)/'PROTON  ','3HELIUM ',
     >                        'ND3     ','LiD     ','NEUTRON '/
       CHARACTER*6 EXPERIMENT
       CHARACTER*60 TITLE
       CHARACTER*9 DATENOW/'   040315'/
       CHARACTER*8 TIMENOW, CLOCK_, DATE
       CHARACTER*80 FileText(30)
       EXTERNAL DATE
cFRW   EXTERNAL CLOCK_
       COMMON /KINLIST/ERC,EPRC,THRC,EINT,Z,XCUTRC
       COMMON /INFO/EXTERNAL,NEXT


       EXTERNAL = .TRUE.
       FL_POL = .TRUE.
       FL_UNPOL = .TRUE.


cfrw   read command line flag for output format
 
       call getarg(2,InputFile)
       if (InputFile == 'high') then 
         HiPres = .true.
         write(6,*) ' --- writing Brief, High Precision output ---'
       else                         ! use default if none specified
         HiPres = .false.
       endif

cfrw   get input file name from command line
 
       call getarg(1,InputFile)
       if (InputFile == ' ') then     ! use default if none specified
         InputFile = 'rcslacpol.file'
       endif
       write(6,*) ' --- using input file >', InputFile, '< ---'
 
       InFile = InputFile
       OPEN (UNIT=7,FILE=InFile, STATUS='OLD', err=9911)
       read(7,*) INTPEAKING
       read(7,*) EXTPEAKING
c       READ(7,'(1X,L1)') INTPEAKING
c       READ(7,'(1X,L1)') EXTPEAKING
       READ(7,'(1X,A3)') TARG
       READ(7,'(1X,D5.3)') PFERMI
       READ(7,'(1X,A4)') POLTYPE
       READ(7,'(1X,A6)') EXPERIMENT
       READ(7,'(1X,I2)') IFFMOD
       READ(7,'(1X,I2)') IPOL
       READ(7,'(1X,I2)') IPOLRES
       READ(7,'(1X,I2)') IPAULI
       READ(7,'(1X,I2)') IA1         
       READ(7,'(1X,I2)') IEXTERNAL
c        READ(7,'(1X,I2,//////////)') AsymChoice
       READ(7,'(1X,I2,/////////)') AsymChoice
       READ(7,'(1X,I2,//////)') SFchoice
       print*, AsymChoice, SFchoice
       READ(7,'(A40)') FILENAME1
       READ(7,'(A40)') FILENAME2
       READ(7,'(A40,/)') FILENAME3
       print*, FILENAME1, FILENAME2, FILENAME3
C       READ(7,*) DYNAMIC_MODEL
       READ(7,*) NMC
       READ(7,*) NORES
       READ(7,*) BODEK1
       READ(7,*) ERROR
       READ(7,*) TARGNEG
       READ(7,*) TARGPOS
       READ(7,*) DELTEST
       READ(7,*) ZTEST
       READ(7,*) MULTISOFT
ckag
       IF(POLTYPE.EQ.'ARBI') THEN
         READ(7,*) TS_ALPHA
         READ(7,*) TS_BETA
         TS_ALPHA = TS_ALPHA*RADCON
         TS_BETA = TS_BETA*RADCON
         print*, TS_ALPHA, TS_BETA
       ENDIF
       REWIND(7)
       DO I = 1,26
         READ(7,'(A80)') FileText(I)
c        write(6,'(''>'',A80,''<'')') FileText(I)
       ENDDO

      write(6,*) 'INTPEAKING', INTPEAKING
      write(6,*) 'EXTPEAKING', EXTPEAKING
      write(6,*) 'TARG ', TARG
      write(6,*) 'PFERMI', PFERMI
      write(6,*) 'POLTYPE ', POLTYPE
      write(6,*) 'EXPERIMENT ', EXPERIMENT
      write(6,*) 'IFFMOD', IFFMOD
      write(6,*) 'IPOL', IPOL
      write(6,*) 'IPOLRES', IPOLRES
      write(6,*) 'IPAULI', IPAULI
      write(6,*) 'IA1', IA1
      write(6,*) 'IEXTERNAL', IEXTERNAL
      write(6,*) 'FILENAME1', FILENAME1
      write(6,*) 'FILENAME2', FILENAME2
      write(6,*) 'FILENAME3', FILENAME3
c      write(6,*) 'DYNAMIC_MODEL', DYNAMIC_MODEL
      write(6,*) 'NMC', NMC
      write(6,*) 'NORES', NORES
      write(6,*) 'BODEK1', BODEK1
      write(6,*) 'ERROR',  ERROR
      write(6,*) 'TARGNEG', TARGNEG
      write(6,*) 'TARGPOS', TARGPOS
      write(6,*) 'DELTEST', DELTEST
      write(6,*) 'ZTEST', ZTEST
      write(6,*) 'MULTISOFT', MULTISOFT


! Choose electron as incident particle
       LEPTON = 'ELEC'

!Integration parameters: DO NOT CHANGE
       EPS = 1.0D-4
       H1 = 0.01D0
       HMIN = 1.0D-30

! Default is tails on. Flag will be set appropriately in code when needed.
       TAIL_ON = .TRUE.

! Following flag is true for normal running
       DEPOL = .TRUE.

       LEN1 = INDEX(FILENAME1,'  ') - 1
       LEN2 = INDEX(FILENAME2,'  ') - 1
       LEN3 = INDEX(FILENAME3,'  ') - 1
       IF(LEN1.EQ.-1) LEN1 = LEN(FILENAME1)
       IF(LEN2.EQ.-1) LEN2 = LEN(FILENAME2)
       IF(LEN3.EQ.-1) LEN3 = LEN(FILENAME3)

       EXPER = EXPERIMENT(1:4)
       print *, EXPER
c-kag       IF(EXPER.EQ.'E155'.OR.EXPER.EQ.'E143') THEN
       IF(EXPER.EQ.'E155'.OR.EXPER.EQ.'E143'.OR.EXPER.EQ.'EG1A'.OR.EXPER.EQ.'EG1B') THEN
         READ(EXPERIMENT(6:6),'(I1)') TMOD
         IF(TMOD.LT.1.OR.TMOD.GT.4) TMOD=1
         WRITE(6,'('' TMOD = '',I1)') TMOD
       ENDIF

       InFile = FILENAME1(2:LEN1)
       OPEN (UNIT=48,FILE=InFile, STATUS='old', err=9911)

       if (.not. HiPres) then

         OutFile = FILENAME2(2:LEN2)
         OPEN (UNIT=10,FILE=OutFile, STATUS='unknown', err=9912)  ! Output
c-kag  printout cross sections 
         OutFile = FILENAME3(2:LEN3)
         OPEN (UNIT=20,FILE=OutFile, STATUS='NEW', err=9912)      ! Output file


c        WRITE(10,'('' This file was created on VAX at '',A5,'' on'',
c    >       A9, '' by LMS'',//)') TIMENOW(1:5),DATENOW
c        WRITE(10,'('' This file was created on UNIX at '',A8,'' on '',
c    >        A8, '' by FRW with code by LMS'',//)') CLOCK_(),DATE()
         WRITE(10,'('' This file was created on Linux on '',
     >        A10, '' by RCSLACPOL'',//)') DATENOW
c-kag
         WRITE(20,'('' This file was created on Linux on '',
     >        A10, '' by RCSLACPOL'',//)') DATENOW

         WRITE(10,4)
c-kag
         WRITE(20,5)

       else   ! use high-precision output format

         FILENAME2 = FILENAME2(2:LEN2) // '.high'
         open(31, file=FILENAME2, status='unknown')

c        WRITE(31,'('' This file was created on UNIX at '',A8,'' on '',
c    >        A8, '' by FRW with code by LMS'',//)') CLOCK_(),DATE()
c        WRITE(10,'('' This file was created on Linux on '',  ! pkg: B14, unit 10 is not open in 'high' mode (made a stray fort.10)
c    >        A8, '' by RCSLACPOL'',//)') DATENOW

         write(31,*) '   xBj    Q2      A0        A1'

       endif

       WRITE(6,4)

       IF(IPAULI.EQ.4) THEN
         IF(TARG.EQ.'ND3') CALL Q_E_VANORDEN_INITnew(1.D0,2.D0,PFERMI,1)       
         IF(TARG.EQ.'LID') CALL Q_E_VANORDEN_INITnew(1.D0,2.D0,PFERMI,1)       
         IF(TARG.EQ.'HE3') CALL Q_E_VANORDEN_INITnew(2.D0,3.D0,PFERMI,1)  
       ENDIF
     
4      FORMAT(1X,'  X      Q2    THETA    A0      A1_I    A0/A1_I',
     >           ' ADIFF_I  DELU_I   DELP_I    A1_E    A0/A1_E',
     >           ' ADIFF_E    FRC      ARC    DELU_E   DELP_E')
c-kag
5      FORMAT(1X,'  X     Q2   THETA   A  ELTAILA QTAILA',
     >           ' INTAILA RADA RADANOTAIL P ELTAILP',
     >           ' QTAILP INTAILP RADP')

       NPTS = 0
       PL = -1.D0
       PN = 1.D0
       READ(48,'(/)')
10     CONTINUE
       print*,'Loop over kinematics'
! Read in and loop over kinematics.
       IF(POLTYPE.EQ.'ARBI') THEN
         READ(48,'(3D10.3,D10.4,D10.3)',END=999) E,EP,THETAD,
     >     XCUT,SCAT_PHIR
       print*,'read variables'
       ELSE
         READ(48,'(3D10.3,D10.4)',END=999) E,EP,THETAD,XCUT
       ENDIF
       print*,'start calculation'
       SCAT_PHIR = SCAT_PHIR*RADCON

       ENERGY = E
       ERC = E
       EPRC = EP
       XCUTRC = XCUT


       THRC = THETAD
       NPTS = NPTS + 1
       NEXT = NPTS
       IP = 1

       IF(ZTEST) Z = 1.D0
       IF(EXPER.EQ.'E80 '.OR.EXPER.EQ.'E130') THEN
         IF(.NOT.ZTEST) Z = 7.D0
         TB = 0.04294D0
         TA = 0.04414D0
         CALL INTSIMPLE(TB,TA,NPTS,Q2OUT)
       ELSEIF(EXPER.EQ.'E142') THEN
         IF(.NOT.ZTEST) Z = 14.D0
         CALL INTE142(NPTS,Q2OUT)
       ELSEIF(EXPER.EQ.'E143'.OR.EXPER.EQ.'E155') THEN
         IF(.NOT.ZTEST) Z = 7.D0
         IF(EXPER.EQ.'E143') CALL INTE143(TMOD,NPTS,Q2OUT)
         IF(EXPER.EQ.'E155') CALL INTE155(TMOD,NPTS,Q2OUT)
       ELSEIF(EXPER.EQ.'E154') THEN
         IF(.NOT.ZTEST) Z = 14.D0
         CALL INTE154(NPTS,Q2OUT)
       ELSEIF(EXPER.EQ.'EG1A') THEN
         IF(.NOT.ZTEST) Z = 7.D0
         CALL INTEG1(TMOD,NPTS,Q2OUT)
       ELSEIF(EXPER.EQ.'EG1B') THEN
         IF(.NOT.ZTEST) Z = 7.D0
         CALL INTEG1B(TMOD,NPTS,Q2OUT)
       ENDIF 


       PP_ARAD_E(NPTS) = PP_SIGRADP(NPTS)/PP_SIGRADA(NPTS)
       PP_RAT1_E(NPTS) = PP_A0(NPTS)/PP_ARAD_E(NPTS)
       IF(PP_SIGP(NPTS).NE.0.D0) THEN
         PP_DELTP_E(NPTS) = (PP_SIGRADP(NPTS)/PP_SIGP(NPTS)-1.0)
     >                      *100.0
       ENDIF
       PP_DELTA_E(NPTS) = (PP_SIGRADA(NPTS)/PP_SIGA(NPTS)-1.0)*100.0
       PP_ADIFF_E(NPTS) = (PP_A0(NPTS) - PP_ARAD_E(NPTS))*100.D0

       PP_FRC_E(NPTS) = PP_SIGRADANOTAIL(NPTS)/PP_SIGRADA(NPTS) 
       PP_ARC_E(NPTS) = (PP_A0(NPTS) - 
     >                   PP_ARAD_E(NPTS)/PP_FRC_E(NPTS))*100.D0

       IF(POLTYPE.EQ.'TRAN'.AND.IPOL.EQ.5) PP_DELTP_I(NPTS) = 0.D0

35     WRITE(6,11) PP_X(NPTS), Q2OUT, THETAD, PP_A0(NPTS),
     >    PP_ARAD_I(NPTS), PP_RAT1_I(NPTS), PP_ADIFF_I(NPTS), 
     >    PP_DELTA_I(NPTS), PP_DELTP_I(NPTS), PP_ARAD_E(NPTS),  
     >    PP_RAT1_E(NPTS), PP_ADIFF_E(NPTS), PP_FRC_E(NPTS),  
     >    PP_ARC_E(NPTS), PP_DELTA_E(NPTS), PP_DELTP_E(NPTS)

       if (.not. HiPres) then

         WRITE(10,11) PP_X(NPTS), Q2OUT, THETAD, PP_A0(NPTS),
     >     PP_ARAD_I(NPTS), PP_RAT1_I(NPTS), PP_ADIFF_I(NPTS), 
     >     PP_DELTA_I(NPTS), PP_DELTP_I(NPTS), PP_ARAD_E(NPTS),  
     >     PP_RAT1_E(NPTS), PP_ADIFF_E(NPTS), PP_FRC_E(NPTS),  
     >     PP_ARC_E(NPTS), PP_DELTA_E(NPTS), PP_DELTP_E(NPTS)

c-kag
       write(20,12) PP_X(NPTS), Q2OUT, THETAD, PP_SIGA(NPTS),
     >   PP_SIGELTAILA(NPTS), PP_SIGQTAILA(NPTS), PP_SIGINTAILA(NPTS), 
     >   PP_SIGRADA(NPTS),
     >   PP_SIGRADANOTAIL(NPTS), PP_SIGP(NPTS), PP_SIGELTAILP(NPTS),
     >   PP_SIGQTAILP(NPTS), PP_SIGINTAILP(NPTS), PP_SIGRADP(NPTS)

       else

         write(31,15) PP_X(NPTS), Q2OUT, PP_A0(NPTS), PP_ARAD_E(NPTS)

       endif

c11     FORMAT(F6.3,F6.2,F7.3,F7.4,F8.4,F8.3,F7.3,2F8.2,F8.4,2F8.3,
c     >        F7.3,F8.3,2F8.2)
11     FORMAT(F6.3,1x,F6.2,1x,F7.3,1x,F7.4,1x,F8.4,1x,F8.3,1x,F7.3,
     >        1x,F8.2,1x,F9.2,1x,F8.4,1x,F8.3,1x,F8.3,1x,
     >        F7.3,1x,F9.3,1x,F8.2,1x,F9.2)
c-kag
c12     format(F6.3,1x,F6.2,1x,F7.3,1x,11(F9.3,1x))
c12     format(F6.3,1x,F6.2,1x,F7.3,1x,11(F11.3,1x))
12     format(F6.3,1x,F6.3,1x,F7.3,1x,11(E12.5,1x))
15     FORMAT(f7.4, f6.2, 2f10.7)


       GO TO 10
999    CONTINUE

       IF(TARG.EQ.'NH3') IT = 1
       IF(TARG.EQ.'HE3') IT = 2
       IF(TARG.EQ.'ND3') IT = 3
       IF(TARG.EQ.'LID') IT = 4
       IF(TARG.EQ.'NEU') IT = 5

       if (.not. HiPres) then
         IF(INTPEAKING) WRITE(10,'(/,'' Peaking approximation used '',
     >     ''for INTERNAL.'')')
         IF(.NOT.INTPEAKING) WRITE(10,'(/,'' Peaking approximation'',
     >     '' was NOT used for INTERNAL.'')')

         IF(EXTPEAKING) WRITE(10,
     >     '('' Peaking approximation used for '',''EXTERNAL.'')')
         IF(.NOT.EXTPEAKING) WRITE(10,
     >     '('' Peaking approximation'',
     >         '' was NOT used for EXTERNAL.'')')

         WRITE(10,'('' E0 = '',F6.2)') ENERGY
         WRITE(10,'(1X,A8,'' target'')') TARGETS(IT)
         WRITE(10,'(1X,A4,'' mode'',/)') POLTYPE
         WRITE(10,'('' A0 is the Born asymmetry '',
     >                    '': either A_parr or A_perp'')')
         WRITE(10,'('' A1 is the radiated asymmetry'')')
         WRITE(10,'('' DELU is the unpolarized cross section '',
     >             ''correction: sigu = sigbornu*(1+DELU/100)'')')
         WRITE(10,'('' DELP is the polarized cross section component'',
     >            '' correction: sigp = sigbornp*(1+DELP/100)'')')
         WRITE(10,'('' ADIFF = (A0 - A1)*100.0'')')
         WRITE(10,'('' FRC = RC tail dilution = Rate DIS/'',
     >                            ''(Rate DIS + Rate tails)'')')
         WRITE(10,'('' ARC = (A0 - A1/FRC)*100.0'')')
         WRITE(10,'('' _I denotes internally radiated'')')
         WRITE(10,'('' _E denotes fully radiated: '',
     >                          ''internal and external'')')
       endif

cfrw       WRITE(10,'(/,/,'' Input file used:  '')')
cfrw       DO I = 1,25
cfrw         WRITE(10,'(A80)') FileText(I)
cfrw       ENDDO


       CLOSE(UNIT=48)
       if (.not. HiPres) then
         CLOSE(UNIT=10)
       else
         CLOSE(UNIT=31)     ! for high-precision output file
       endif

       goto 9123

c error handling block

9911   write(6,*) ' '
       write(6,*) ' = = = = =   E R R O R   = = = ='
       write(6,*) ' '
       write(6,*) ' could not open INPUT file'
       write(6,*) ' >', InFile, '<'
       write(6,*) ' '
       goto 9123

9912   write(6,*) ' '
       write(6,*) ' = = = = =   E R R O R   = = = ='
       write(6,*) ' '
       write(6,*) ' could not open OUTPUT file'
       write(6,*) ' >', OutFile, '<'
       write(6,*) ' '
       goto 9123


c DONE

9123   continue

       STOP
       END
*******************************************************************************


       SUBROUTINE INTSIMPLE(TB,TA,NPTS,Q2OUT)
*******************************************************************************
* This routine is for evaluating external+internal RC's for a single TB and TA
*
* 7/97, LMS.
*******************************************************************************
       IMPLICIT NONE
       INCLUDE 'radcon.inc'
       INCLUDE 'radvarfix.inc'
       INCLUDE 'instruct.inc'
       INCLUDE 'prinplot.inc'
 
       LOGICAL EXTFLAG
       INTEGER NPTS, IS, NEXT
       REAL*8 TB, TA, SIGRU, SIGRUNT, SIGRP, Q2OUT,SANSWER, 
     >        SIGMAR, MULT

       COMMON /INFO/EXTFLAG,NEXT

       NEXT = NPTS
       FL_POL = .TRUE.
       FL_UNPOL = .TRUE.
       EXTFLAG = .FALSE.          !turn off momentarily.
       SANSWER = SIGMAR(E,EP,THETAD)
       Q2OUT = Q2

       EXTFLAG = .TRUE.
       NEXT = 500

       CALL RADCROSS(TB,TA,SIGRU,SIGRUNT,SIGRP)

       PP_SIGRADA(NPTS) = SIGRU
       PP_SIGRADANOTAIL(NPTS) = SIGRUNT
       PP_SIGRADP(NPTS) = SIGRP

       RETURN
       END
*******************************************************************************

       SUBROUTINE INTE142(NPTS,Q2OUT)
*******************************************************************************
* This routine is for integrating internal+external corrections over target 
* for E142.
*
* 7/97, LMS.
*******************************************************************************
       IMPLICIT NONE
       INCLUDE 'radcon.inc'
       INCLUDE 'radvarfix.inc'
       INCLUDE 'instruct.inc'
       INCLUDE 'prinplot.inc'
 
       LOGICAL EXTFLAG
       INTEGER NPTS, IS, NEXT
       REAL*8 TB, TA, TLEN, TTOT, SIGRU, SIGRP, Q2OUT,
     >        SANSWER, SIGRUTOT, SIGRPTOT, SIGMAR, MULT,
     >        SIGRUNT, SIGRUNTTOT

       REAL*8 TA4(4)/0.29D0, 0.16D0, 0.085D0, 0.001D0/,
     >        TLEN4(4)/0.645D0, 2.055D0, 16.35D0, 10.95D0/,
     >        TA7(4)/0.40D0, 0.27D0, 0.055D0, 0.001D0/,
     >        TLEN7(4)/2.85D0, 5.61D0, 14.52D0, 7.02D0/
       COMMON /INFO/EXTFLAG,NEXT

       TB = 0.D0
       TTOT = 0.D0
       SIGRUTOT = 0.D0
       SIGRUNTTOT = 0.D0
       SIGRPTOT = 0.D0
       NEXT = NPTS
       FL_POL = .TRUE.
       FL_UNPOL = .TRUE.
       EXTFLAG = .FALSE.          !turn off momentarily.
       SANSWER = SIGMAR(E,EP,THETAD)
       Q2OUT = Q2

       EXTFLAG = .TRUE.
       NEXT = 500

       DO IS = 1,4
         IF(THETAD.LT.5.5) THEN
           TA = TA4(IS) 
           TLEN = TLEN4(IS)
         ELSEIF(THETAD.GT.5.5.AND.THETAD.LT.8.5) THEN
           TA = TA7(IS) 
           TLEN = TLEN7(IS)
         ENDIF
         TTOT = TTOT + TLEN

         CALL RADCROSS(TB,TA,SIGRU,SIGRUNT,SIGRP)

         SIGRUTOT = SIGRUTOT + SIGRU*TLEN
         SIGRUNTTOT = SIGRUNTTOT + SIGRUNT*TLEN
         SIGRPTOT = SIGRPTOT + SIGRP*TLEN
       ENDDO
       PP_SIGRADA(NPTS) = SIGRUTOT/TTOT
       PP_SIGRADANOTAIL(NPTS) = SIGRUNTTOT/TTOT
       PP_SIGRADP(NPTS) = SIGRPTOT/TTOT

       RETURN
       END
*******************************************************************************


       SUBROUTINE INTE154(NPTS,Q2OUT)
*******************************************************************************
* This routine is for integrating internal+external corrections over target
* for JLab-97-103, g2n, Averett/Korsch and JLab-99-117, A_1, Chen/Meziani/Souder.
*
* 9/01 kag.

*upstream 6.4e-3
*downstream 43.0e-3 at 18.6 deg, 48.5e-3 at 15.8 deg

*******************************************************************************
       IMPLICIT NONE
       INCLUDE 'radcon.inc'
       INCLUDE 'radvarfix.inc'
       INCLUDE 'instruct.inc'
       INCLUDE 'prinplot.inc'

       LOGICAL EXTFLAG
       INTEGER NPTS, IS, NEXT
       REAL*8 TA, TB, SIGRU, SIGRP, Q2OUT,
     >        SANSWER, SIGMAR, MULT,
     >        SIGRUNT

C For Shapiro:
       REAL*8 TB15/0.0064/,
     >        TB18/0.0064/,
     >        TA15/0.0485/,
     >        TA18/0.0430/
C For A_1 target:
       REAL*8 TB35/0.00773/,
     >        TB45/0.00758/,
     >        TA35/0.04436/,
     >        TA45/0.03541/

       COMMON /INFO/EXTFLAG,NEXT

       NEXT = NPTS
       FL_POL = .TRUE.
       FL_UNPOL = .TRUE.
       EXTFLAG = .FALSE.          !turn off momentarily.
       SANSWER = SIGMAR(E,EP,THETAD)
       Q2OUT = Q2

       EXTFLAG = .TRUE.
       NEXT = 500

       IF(THETAD.GT.15.0.and.THETAD.LT.16.0) THEN
         TB = TB15
         TA = TA15
       ELSEIF(THETAD.GT.18.0.and.THETAD.LT.19.0) THEN
         TB = TB18
         TA = TA18
       ELSEIF(THETAD.GT.34.5.and.THETAD.LT.35.5) THEN
         TB = TB35
         TA = TA35
       ELSEIF(THETAD.GT.44.5.and.THETAD.LT.45.5) THEN
         TB = TB45
         TA = TA45
       ELSE
         TB = 0
         TA = 0
         print*,'rcslacpol: bad scattering angle in INTE154'
       ENDIF

       CALL RADCROSS(TB,TA,SIGRU,SIGRUNT,SIGRP)

       PP_SIGRADA(NPTS) = SIGRU
       PP_SIGRADANOTAIL(NPTS) = SIGRUNT
       PP_SIGRADP(NPTS) = SIGRP

       RETURN
       END
*******************************************************************************

       SUBROUTINE INTE154_ORIG(NPTS,Q2OUT)
*******************************************************************************
* This routine is for integrating internal+external corrections over target 
* for E154.
*
* 7/96, LMS.
*******************************************************************************
       IMPLICIT NONE
       INCLUDE 'radcon.inc'
       INCLUDE 'radvarfix.inc'
       INCLUDE 'instruct.inc'
       INCLUDE 'prinplot.inc'
 
       LOGICAL EXTFLAG
       INTEGER NPTS, IS, NEXT
       REAL*8 TA, TB, TLEN, TTOT, SIGRU, SIGRP, Q2OUT,
     >        SANSWER, SIGRUTOT, SIGRPTOT, SIGMAR, MULT,
     >        SIGRUNT, SIGRUNTTOT

C For Picard:
       REAL*8 TB2(4)/0.00054D0, 0.00060D0, 0.00065D0, 0.00082D0/,
     >        TA2(4)/0.14631D0, 0.19431D0, 0.04434D0, 0.00067D0/,
     >        TLEN2(4)/3.D0, 5.D0, 2.D0, 20.D0/,
     >        TB5(4)/0.00062D0, 0.00075D0, 0.00081D0, 0.00090D0/,
     >        TA5(4)/0.07416D0, 0.09616D0, 0.04416D0, 0.00059D0/,
     >        TLEN5(4)/14.D0, 4.D0, 2.D0, 10.D0/
c-kag  see Dave Reyna, E154 Tech note #52.  TB2(5), TA2(5) are before and after
c-kag	target thicknesses for the 2(5)-degree spectrometer in radiation lengths
c-kag   the 4 sets of numbers correspond to z=0-3cm,3-8cm,8-10cm and 10-30cm in the z
c-kag	direction.  The radiative correction is the weighted average of each of these
c-kag	four areas in the target.

       COMMON /INFO/EXTFLAG,NEXT

       TTOT = 0.D0
       SIGRUTOT = 0.D0
       SIGRUNTTOT = 0.D0
       SIGRPTOT = 0.D0
       NEXT = NPTS
       FL_POL = .TRUE.
       FL_UNPOL = .TRUE.
       EXTFLAG = .FALSE.          !turn off momentarily.
       SANSWER = SIGMAR(E,EP,THETAD)
       Q2OUT = Q2

       EXTFLAG = .TRUE.
       NEXT = 500

       DO IS = 1,4
         IF(THETAD.LT.3.5) THEN
           TB = TB2(IS)
           TA = TA2(IS) 
           TLEN = TLEN2(IS)
         ELSEIF(THETAD.GT.5.0.AND.THETAD.LT.6.0) THEN
           TB = TB5(IS)
           TA = TA5(IS) 
           TLEN = TLEN5(IS)
         ENDIF
         TTOT = TTOT + TLEN

         CALL RADCROSS(TB,TA,SIGRU,SIGRUNT,SIGRP)

         SIGRUTOT = SIGRUTOT + SIGRU*TLEN
         SIGRUNTTOT = SIGRUNTTOT + SIGRUNT*TLEN
         SIGRPTOT = SIGRPTOT + SIGRP*TLEN
       ENDDO
       PP_SIGRADA(NPTS) = SIGRUTOT/TTOT
       PP_SIGRADANOTAIL(NPTS) = SIGRUNTTOT/TTOT
       PP_SIGRADP(NPTS) = SIGRPTOT/TTOT

       RETURN
       END
*******************************************************************************

       SUBROUTINE RADCROSS(TB,TA,SIGRU,SIGRUNT,SIGRP)
*******************************************************************************
* This routine is for evaluating fully radiated cross sections for some 
* TB and TA
*
* 7/97, LMS.
*******************************************************************************
       IMPLICIT NONE
       INCLUDE 'radvarfix.inc'
       INCLUDE 'instruct.inc'
 
       REAL*8 TB, TA, TB1, TA1, SIGRU, SIGRP, SIGRUNT, MULT

       MULT = 1.D0
       IF(TARGNEG.OR.TARGPOS) THEN
         IF(TARGNEG) MULT = 0.95D0
         IF(TARGPOS) MULT = 1.05D0
       ENDIF
ckag	temporary fix for no external
c       MULT = 0
       TB1 = TB*MULT
       TA1 = TA*MULT

! Tails are turned off for calculation of dilution rc which is the ratio of
! rates from DIS to DIS+tails. Tail is defined by events with x > XCUT which
! is read from the kinematic input file. 
       IF(TB.GT.0.D0) THEN                 ! Full external calculation
         FL_POL = .FALSE.
         FL_UNPOL = .TRUE.
         IF(IEXTERNAL.EQ.1) CALL EXTERN2(TB1,TA1,SIGRU)
         IF(IEXTERNAL.EQ.2) CALL EXTERN2NEW(TB1,TA1,SIGRU)
         IF(XCUT.LT.1.0) THEN
           TAIL_ON = .FALSE.
           IF(IEXTERNAL.EQ.1) CALL EXTERN2(TB1,TA1,SIGRUNT)
           IF(IEXTERNAL.EQ.2) CALL EXTERN2NEW(TB1,TA1,SIGRUNT)
           TAIL_ON = .TRUE.
         ENDIF
         FL_POL = .TRUE.
         FL_UNPOL = .FALSE.
         IF(IEXTERNAL.EQ.1) CALL EXTERN2(TB1,TA1,SIGRP)
         IF(IEXTERNAL.EQ.2) CALL EXTERN2NEW(TB1,TA1,SIGRP)
       ELSE                                ! External after scattering only
         FL_POL = .FALSE.
         FL_UNPOL = .TRUE.
         IF(IEXTERNAL.EQ.1) CALL EXTERN1(TA1,SIGRU)
         IF(IEXTERNAL.EQ.2) CALL EXTERN1NEW(TA1,SIGRU)
         IF(XCUT.LT.1.0) THEN
           TAIL_ON = .FALSE.
           IF(IEXTERNAL.EQ.1) CALL EXTERN1(TA1,SIGRUNT)
           IF(IEXTERNAL.EQ.2) CALL EXTERN1NEW(TA1,SIGRUNT)
           TAIL_ON = .TRUE.
         ENDIF
         FL_POL = .TRUE.
         FL_UNPOL = .FALSE.
         IF(IEXTERNAL.EQ.1) CALL EXTERN1(TA1,SIGRP)
         IF(IEXTERNAL.EQ.2) CALL EXTERN1NEW(TA1,SIGRP)
       ENDIF

       RETURN
       END
*******************************************************************************
 
      FUNCTION trim(instring)

cfrw eventually, this function should duplicate the XLF90 function
c    that one removes trailing spaces from a string and shortens it
c    very convenient for output formatting...

      implicit none

      character(*) trim, instring

      trim = instring

      return
      end
                                   
                                                                            

