
!Isabel Rodríguez Moreno

PROGRAM P2_24_25

	IMPLICIT NONE
	
	REAL :: x
	INTEGER :: t
	DIMENSION x(4)

	REAL :: xout, dat 
	REAL :: temps, posis

	DIMENSION temps(401),posis(401), dat(401,5)
	common/dades/temps,posis



!Utilitzar la subrutina que calcula la posició per  escriure el valor del temps i de los vectors de posició:		
		
	OPEN(100,FILE="P2-24-25-res1.dat")
		DO t=0,400
			
			CALL posicio(t/100.,x)	
			WRITE(10, '(F8.3, 4F12.6)') t, x(1),x(2),x(3),x(4)
			
		ENDDO

	CLOSE(100)

	OPEN(200, FILE="P2-24-25-res1.dat")
		DO t=1,401
			
			READ(200,*) dat(t,1),dat(t,2),dat(t,3),dat(t,4),dat(t,5)
				
			temps(t)=dat(t,1)
			posis(t)=dat(t,4)
				
		ENDDO
	CLOSE(200)

	OPEN(300, FILE="P2-24-25-res2.dat")
		DO t=0,2000
			
			CALL xinterpol(REAL(3*t)/2000.,xout)
				
			WRITE(300,*) REAL(3*t)/2000., xout
			
		ENDDO
	CLOSE(300)
		
END PROGRAM

!Calcular radi k i crear funció phi(k) que calculi la fase inicial i calcular la posició dels 5 pistons i retornar vector x. 


SUBROUTINE posicio(t,x)

IMPLICIT NONE
		
INTEGER :: k
REAL, INTENT(IN) :: t
REAL, INTENT(OUT) :: x(4)
REAL :: L,w
L= 18.5
w = 5
	
DO k=1,4
		
	x(k)=R_k(L,k)*cos(w*t + phi_k(k))+((L**2)-(R_k(L,k)**2)*(sin(w*t + phi_k(k)))**2)**(0.5)

ENDDO
			
CONTAINS 
	REAL FUNCTION R_k(L,k)
		IMPLICIT NONE
		INTEGER :: k
		REAL :: L

		R_k = REAL(L)/REAL(k) - 0.5
				
	END FUNCTION R_k

	REAL FUNCTION phi_k(k)
		IMPLICIT NONE
		INTEGER :: k
		REAL :: pi

		phi_k = ((REAL(k)/5.)**2)*pi 
					
	END FUNCTION phi_K

END SUBROUTINE posicio


!Fer una interpolació de valores en la funció x_k con un polinomio de Lagrange de grado 1	

SUBROUTINE xinterpol(tin,xout)
		
	REAL :: tin,xout
			
	REAL :: D_t,D_x
	DIMENSION D_t(401),D_x(401)
			
	REAL :: t_0,x_0,t_1,x_1
			
	INTEGER :: isel
			
	COMMON/DADES/D_t,D_x
			
	DO isel=1,401
		IF((D_t(isel).ge.tin).and.(D_t(isel-1).le.tin))THEN
				
			t_0=D_t(isel-1)
			t_1=D_t(isel)
			x_0=D_x(isel-1)
			x_1=D_x(isel)
				
		ENDIF
	ENDDO
			
	xout=x_0*(tin-t_1)/(t_0-t_1)+x_1*(tin-t_0)/(t_1-t_0)
		
END SUBROUTINE xinterpol

