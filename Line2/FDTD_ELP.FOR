C              ********************************************
C              *            IN THE NAME OF GOD            *
C              *             M.S.Abrishamian              *
C              *   K.N. Toosi University of Technology    *
C              *               Tehran - Iran              *
C              *             P.O.Box 16315-1355           *
C              *      Email: msabrish@eetd.kntu.ac.ir     *
C              ********************************************
       PROGRAM LINE_WAVE2D

       IMPLICIT NONE
	 INTEGER IMAX,JMAX,NMAX,N
	 PARAMETER(IMAX = 60*6,JMAX = 30*6, NMAX = 10000)

       REAL Hz(IMAX,JMAX), Ey(IMAX,JMAX), Ex(IMAX,JMAX)
	 REAL PI,FR,LAMBDA,C,A,B,DX,DT,U0,E0,CBHZ,DBEX,DBEY,X0,Y0
       INTEGER I,J,IC,JC

	 COMPLEX HZXF(IMAX),HZYF(JMAX),CJ

	 COMMON/AB/A,B,PI,DX,DT,CBHZ,DBEX,DBEY
C-------------------------<< CONSTANTS & DATA >>------------------------	
      CJ = (0.0,1.0)                 ! SQRT(-1)
      PI = 4.0 * DATAN(1.D0)         !  PI= 3.1315
	U0 = 4*PI*1.E-7
	E0 = 1E-9/(36*PI)

	FR = 1.E9
	C= 1./SQRT(U0*E0)

	LAMBDA = C/FR
	A = LAMBDA/2
	B = LAMBDA/4

	DX = LAMBDA/(60*6)

	DT = 0.9*DX/( SQRT(2.0)*C )

	X0 = A/2	! LINE SOURCE LOCATION
	Y0 = B/2	

	IC = IMAX/2 + X0/DX
	JC = JMAX/2 + Y0/DX
C-----------------------------<< OPENING FILES >>-----------------------
	OPEN(1,FILE='sx.p')
 	OPEN(2,FILE='sy.p')
C--------------------------<< INITIALIZATION  >>------------------------
       DO I = 1 , IMAX
	  HZXF(I) = (0.0,0.0)
	  HZYF(I) = (0.0,0.0)
	  DO J = 1 , JMAX
	   Hz(I,J) = 0.0
	   Ex(I,J) = 0.0
	   Ey(I,J) = 0.0
	  ENDDO
       ENDDO

	CBHZ = DT/(U0*DX)
	DBEX = DT/(E0*DX)
	DBEY = DBEX
C-------------------------------------------------------------------------
	 PRINT*,' TIME STEPING STARTS NOW ! '
       DO N = 1 , NMAX	 

	  Hz(IC,JC) = 1E6*SIN(2*PI*FR*N*DT)	 ! SOURCE 
	  Call Fdtd_Hz(IMAX,JMAX,Hz,Ex,Ey)	    
	  Call Fdtd_Ex(IMAX,JMAX,Hz,Ex)	  	  	    	 
	  Call Fdtd_Ey(IMAX,JMAX,Hz,Ey)
	  	

	  DO I = 1 , IMAX
	   HZXF(I) = HZXF(I) + HZ(I,JMAX/2)*EXP(-CJ*2*PI*FR*N*DT)*DT
	  ENDDO

	  DO J = 1 , JMAX
	   HZYF(J) = HZYF(J) + HZ(IMAX/2,J)*CEXP(-CJ*2*PI*FR*N*DT)*DT
	  ENDDO

	  IF(MOD(N,100).EQ.0)THEN
	   PRINT*,N
	  ENDIF

	 ENDDO
C-----------------------------------------------------------------------
      DO I = 1 , IMAX
	 WRITE(1,31) 100*(I-IMAX/2)*DX, ABS(HZXF(I))
	 WRITE(*,31) 100*(I-IMAX/2)*DX, ABS(HZXF(I))
	ENDDO

	 write(*,*)

	DO J = 1 , JMAX
	 WRITE(2,31) 100*(J-JMAX/2)*DX, ABS(HZYF(J))
	 WRITE(*,31) 100*(J-JMAX/2)*DX, ABS(HZYF(J))
	ENDDO

 31   FORMAT(4X,F10.5,4X,E20.8) 
      STOP
      END
C***********************************************************************
      SUBROUTINE Fdtd_Hz(IMAX,JMAX,Hz,Ex,Ey)
      IMPLICIT NONE
	INTEGER I,J,IMAX,JMAX
      REAL Hz(IMAX,JMAX), Ey(IMAX,JMAX), Ex(IMAX,JMAX)
	REAL A,B,PI,DX,DT,CBHZ,DBEX,DBEY
      COMMON/AB/A,B,PI,DX,DT,CBHZ,DBEX,DBEY

      DO I = 1 , IMAX-1
	 DO J = 1 , JMAX-1
	   Hz(I,J) = Hz(I,J) + CBHZ*( Ex(I,J+1) - Ex(I,J) )   
     &                     - CBHZ*( Ey(I+1,J) - Ey(I,J) )
	 ENDDO
      ENDDO
      RETURN
      END
C***********************************************************************
      SUBROUTINE Fdtd_Ex(IMAX,JMAX,Hz,Ex)
      IMPLICIT NONE
	INTEGER I,J,IMAX,JMAX
      REAL Hz(IMAX,JMAX),Ex(IMAX,JMAX)
	REAL A,B,PI,DX,DT,CBEZ,DBEX,DBEY,G
      COMMON/AB/A,B,PI,DX,DT,CBEZ,DBEX,DBEY
 
      DO I = 1 , IMAX
	 DO J = 2 , JMAX
	  G = ((I-IMAX/2)*DX/A)**2 + ((J-JMAX/2)*DX/B)**2
	  IF( G.GE.1. )THEN
	   Ex(I,J) = 0.0        ! Boundary Condition
	  ELSE
         Ex(I,J) = Ex(I,J) + DBEX*( Hz(I,J) - Hz(I,J-1) )
	  ENDIF
	 ENDDO
      ENDDO

      RETURN
      END
C***********************************************************************
      SUBROUTINE Fdtd_Ey(IMAX,JMAX,Hz,Ey)
	IMPLICIT NONE
	INTEGER IMAX,JMAX,I,J
      REAL Hz(IMAX,JMAX), Ey(IMAX,JMAX)
	REAL A,B,PI,DX,DT,CBHZ,DBEX,DBEY,G
      COMMON/AB/A,B,PI,DX,DT,CBHZ,DBEX,DBEY

      DO I = 2 , IMAX
	 DO J = 1 , JMAX
	  G = ((I-IMAX/2)*DX/A)**2 + ((J-JMAX/2)*DX/B)**2
	  IF( G.GE.1. )THEN
	   Ey(I,J) = 0.0		! Boundary Condition
	  ELSE
	   Ey(I,J) = Ey(I,J) - DBEY*( Hz(I,J) - Hz(I-1,J) )
	  ENDIF
	 ENDDO
      ENDDO

      RETURN
      END
C***********************************************************************
