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
	 PARAMETER(IMAX = 64,JMAX = 34, NMAX = 5000)

       REAL Ez(IMAX,JMAX), Hy(IMAX,JMAX), Hx(IMAX,JMAX)
	 REAL PI,FR,LAMBDA,C,A,B,DX,DT,U0,E0,CBEZ,DBHX,DBHY,X0,Y0
       INTEGER I,J,IC,JC

	 COMPLEX EZXF(IMAX),EZYF(JMAX),CJ

	 COMMON/AB/A,B,PI,DX,DT,CBEZ,DBHX,DBHY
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

	DX = LAMBDA/60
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
	  EZXF(I) = (0.0,0.0)
	  EZYF(I) = (0.0,0.0)
	  DO J = 1 , JMAX
	   Ez(I,J) = 0
	   Hx(I,J) = 0
	   Hy(I,J) = 0
	  ENDDO
       ENDDO
	CBEZ = 	 DT/(E0*DX)

	DBHX = DT/(U0*DX)
	DBHY = DBHX
C-------------------------------------------------------------------------
	 PRINT*,' TIME STEPING STARTS NOW ! '
       DO N = 1 , NMAX	 

	  Ez(IC,JC) = 1000*SIN(2*PI*FR*N*DT)	 ! SOURCE   

	  Call Fdtd_Hx(IMAX,JMAX,Ez,Hx)	  	    	 
	  Call Fdtd_Hy(IMAX,JMAX,Ez,Hy)	
	  Call Fdtd_Ez(IMAX,JMAX,Ez,Hx,Hy)
	  DO I = 1 , IMAX
	   EZXF(I) = EZXF(I) + EZ(I,JMAX/2)*EXP(-CJ*2*PI*FR*N*DT)*DT
	  ENDDO

	  DO J = 1 , JMAX
	   EZYF(J) = EZYF(J) + EZ(IMAX/2,J)*CEXP(-CJ*2*PI*FR*N*DT)*DT
	  ENDDO

	  IF(MOD(N,100).EQ.0)THEN
	   PRINT*,N
	  ENDIF

	 ENDDO
C-----------------------------------------------------------------------
      DO I = 1 , IMAX-5
	 WRITE(1,31) 100*(I-IMAX/2)*DX, ABS(EZXF(I))
	 WRITE(*,31) 100*(I-IMAX/2)*DX, ABS(EZXF(I))
	ENDDO

	DO J = 1 , JMAX
	 WRITE(2,31) 100*(J-JMAX/2)*DX, ABS(EZYF(J))
	 WRITE(*,31) 100*(J-JMAX/2)*DX, ABS(EZYF(J))
	ENDDO

 31   FORMAT(4X,F10.5,4X,E20.8) 
      STOP
      END
C***********************************************************************
      SUBROUTINE Fdtd_Ez(IMAX,JMAX,Ez,Hx,Hy)
      IMPLICIT NONE
	INTEGER I,J,IMAX,JMAX
      REAL Ez(IMAX,JMAX), Hy(IMAX,JMAX), Hx(IMAX,JMAX)
	REAL A,B,PI,DX,DT,G,CBEZ,DBHX,DBHY
      COMMON/AB/A,B,PI,DX,DT,CBEZ,DBHX,DBHY

      DO I = 2 , IMAX
	 DO J = 2 , JMAX
	  G = ((I-IMAX/2)*DX/A)**2 + ((J-JMAX/2)*DX/B)**2

	  IF( G.GT.1. )THEN
	   Ez(I,J) = 0        ! Boundary Condition
	  ELSE
	   Ez(I,J) = Ez(I,J) + CBEZ*( Hy(I,J) - Hy(I-1,J) )   
     &                     - CBEZ*( Hx(I,J) - Hx(I,J-1)  )
	  ENDIF

	 ENDDO
      ENDDO
      RETURN
      END
C***********************************************************************
      SUBROUTINE Fdtd_Hx(IMAX,JMAX,Ez,Hx)
      IMPLICIT NONE
	INTEGER I,J,IMAX,JMAX
      REAL Ez(IMAX,JMAX),Hx(IMAX,JMAX)
	REAL A,B,PI,DX,DT,CBEZ,DBHX,DBHY
      COMMON/AB/A,B,PI,DX,DT,CBEZ,DBHX,DBHY
 
      DO I = 1 , IMAX
	 DO J = 1 , JMAX-1
	  Hx(I,J) = Hx(I,J) - DBHX*( Ez(I,J+1) - Ez(I,J) )
	 ENDDO
      ENDDO

      RETURN
      END
C***********************************************************************
      SUBROUTINE Fdtd_Hy(IMAX,JMAX,Ez,Hy)
	IMPLICIT NONE
	INTEGER IMAX,JMAX,I,J
      REAL Ez(IMAX,JMAX), Hy(IMAX,JMAX)
	REAL A,B,PI,DX,DT,CBEZ,DBHX,DBHY
      COMMON/AB/A,B,PI,DX,DT,CBEZ,DBHX,DBHY

      DO I = 1 , IMAX-1
	 DO J = 1 , JMAX
	  Hy(I,J) = Hy(I,J) + DBHY*( Ez(I+1,J) - Ez(I,J) )
	 ENDDO
      ENDDO

      RETURN
      END
C***********************************************************************
