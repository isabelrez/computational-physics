PROGRAM P7_24_25

    IMPLICIT NONE
    INTEGER :: i, ndades
    DOUBLE PRECISION :: a,b, g, l, m, Tn, wn, ekin, epot, h, funcio1, funcio2, funcio3
    DOUBLE PRECISION, PARAMETER:: pi = 4.0D0*atan(1.0D0)
    DOUBLE PRECISION, DIMENSION (:), allocatable :: p, theta, t

    EXTERNAL funcio1, funcio2, funcio3
    COMMON/constants/m, l, g
	
	!Donem valors a les constants:
	m = 0.98D0  !en kg
	l = 1.07D0  !en m
	g = 10.44D0  !en m/s^2
    wn = SQRT(g/l)
	Tn = (2.D0*pi)/wn
	
	
    ! Apartat a: Petites oscil·lacions. Estudi dinàmica del pèndol per angles petits amn el mètode d'Euler normal

    OPEN(10,file="P7-24-25-res.dat",status="old")
    WRITE(10,"(A,/)") "#Resultats del mètode Euler per petites oscil·lacions"

	ndades = 1500
	ALLOCATE(p(ndades+1),theta(ndades+1),t(ndades+1))
	
    !Generem dades per Euler normal
	CALL Euler_normal(theta,p,0.D0,7.D0*Tn,0.D0,0.025D0,ndades,funcio2,funcio3)
	
	!Guardem les dades al fitxer per Euler normal
	h = abs(7.D0*Tn)/ndades
	DO i = 1, ndades+1
		t(i) = a + dble(i-1)*h
		WRITE(10,'(F20.14,2x,F20.14,2x,F20.14)') t(i), theta(i), p(i)
	END DO
	
    WRITE(10,"(/,A,/)") "#Resultats del mètode Euler de segon ordre per petites oscil·lacions"

    !Generem dades per Euler de 2n ordre
	CALL Euler_ordre2(theta,p,0.D0,7.D0*Tn,0.D0,0.025D0,ndades,funcio2,funcio3)
	
    !Apartat b: Oscil·lacions grans. Estudi de la dinàmica del pèndol oscilacions grans.
    
    DEALLOCATE(p,theta,t)
    WRITE(10,"(/,A,/)") "#Resultats del mètode d'Euler per grans oscil·lacions"

    ndades = 1500

    ALLOCATE(p(ndades+1),theta(ndades+1),t(ndades+1))

    CALL Euler_normal(theta,p,0.D0,7.D0*Tn,0.D0,pi-0.15D0,ndades,funcio1,funcio2)


    WRITE(10,"(/,A,/)") "#Resultats del mètodo d'Euler de segon ordre per grans oscil·lacions"

    CALL Euler_ordre2(theta,p,0.D0,7.D0*Tn,0.D0,pi-0.15D0,ndades,funcio1,funcio2)

    !Apartat c: Energia. Calcular l'energia cinètica, potencial i energia total del pèndol. Estudiar l'evolució i comparar els dos mètodes.

    DEALLOCATE(p,theta,t)   
    WRITE(10,"(/,A,/)") "#Resultats del mètodo d'Euler per φ(0) = pi - 0.025, φ'(0) = 0.12:"

    ndades = 1500
    a = 0.D0 
    b = 7.D0*Tn
    h = abs(a-b)/ndades

    ALLOCATE(p(ndades+1),theta(ndades+1),t(ndades+1))

    CALL Euler_normal(theta,p,0.D0,7.D0*Tn,0.12D0,pi-0.025D0,ndades,funcio1,funcio2)

    WRITE(10,"(/,A,/)") "#Resultats del mètode d'Euler: Ekin(t), Epot(t) i Etotal(t) per φ(0) = pi - 0.025, φ'(0) = 0.12"
    DO i = 1 , ndades+1
	    t(i) = a + dble(i-1)*h
	    WRITE(10,"(F20.14,2x,F20.14,2x,F20.14,2x,F20.14)") t(i), ekin(p(i)), epot(theta(i)), ekin(p(i)) + epot(theta(i))
    END DO

    WRITE(10,"(/,A,/)") "#Resultats del mètode d'Euler d'ordre 2 per a  φ(0) = pi - 0.025, φ'(0) = 0.12:"

    CALL Euler_ordre2(theta,p,0.D0,7.D0*Tn,0.12D0,pi-0.025D0,ndades,funcio1,funcio2)

    WRITE(10,"(/,A,/)") "#Resultats d'Euler d'ordre 2: Ekin(t), Epot(t) y Etotal(t) para φ(0) = pi - 0.025, φ'(0) = 0.12"
    DO i = 1 , ndades+1
	    t(i) = a + dble(i-1)*h
	    WRITE(10,"(F20.14,2x,F20.14,2x,F20.14,2x,F20.14)") t(i), ekin(p(i)), epot(theta(i)), ekin(p(i)) + epot(theta(i))
    END DO

    !Apartat d: Transició. Considerar la dinàmica i comparar.
    
    DEALLOCATE(p,theta,t)
    WRITE(10,"(/,A,/)") "#(+) Resultats del mètode d'Euler d'ordre 2 per a φ(0) = 0 , φ'(0) = 2*√g/l +0.05"

    ndades = 6000
    a = 0.D0 
    b = 15.D0*Tn
    h = abs(a-b)/ndades

    ALLOCATE(p(ndades+1),theta(ndades+1),t(ndades+1))

    CALL Euler_ordre2(theta,p,0.d0,15.d0*Tn,2.d0*dsqrt(g/l)+0.05d0,0.d0,ndades,funcio1,funcio2)

    WRITE(10,"(/,A,/)") "#(-) Resultats del mètode d'Euler d'ordre 2 per a φ(0) = 0 , φ'(0) = 2*√g/l - 0.05"

    CALL Euler_ordre2(theta,p,0.d0,15.d0*Tn,2.d0*dsqrt(g/l)-0.05d0,0.d0,ndades,funcio1,funcio2)

    !Apartat e. Convergència del mètode. Estudiar l'evolució de l'energia total del sistema com a funció del temps.
    
    !ndades = 300: 
    DEALLOCATE(p,theta,t)
    WRITE(10,"(/,A,/)") "# Resultats del mètode d'Euler d'ordre 2 per a φ(0) = 2.87 , φ'(0) = 0 per ndades = 300"

    ndades = 300
    a = 0.D0 
    b = 11.D0*Tn
    h = abs(a-b)/ndades

    ALLOCATE(p(ndades+1),theta(ndades+1),t(ndades+1))
    CALL Euler_ordre2(theta,p,0.D0,11.D0*Tn,0.D0,2.87D0,ndades,funcio1,funcio2)

    WRITE(10,"(/,A,/)") "#Resultats del mètode d'Euler d'ordre 2 per Etotal(t) per a φ(0) = 2.87 , φ'(0) = 0 per ndades = 300"
    DO i = 1 , ndades+1
	    t(i) = a + dble(i-1)*h
	    WRITE(10,"(F20.14,2x,F20.14,2x,F20.14,2x,F20.14)") t(i), ekin(p(i)) + epot(theta(i))
    END DO

    ! ndades = 550

    DEALLOCATE(p,theta,t)
    WRITE(10,"(/,A,/)") "#Resultats del mètode d'Euler d'ordre 2 per a φ(0) = 2.87 , φ'(0) = 0 per ndades = 550"

    ndades = 550
    a = 0.D0 
    b = 11.D0*Tn
    h = abs(a-b)/ndades

    ALLOCATE(p(ndades+1),theta(ndades+1),t(ndades+1))
    CALL Euler_ordre2(theta,p,0.D0,11.D0*Tn,0.D0,2.87D0,ndades,funcio1,funcio2)

    WRITE(10,"(/,A,/)") "#Resultats del mètode d'Euler d'ordre 2: Etotal(t) per φ(0) = 2.87 , φ'(0) = 0 per ndades = 550"
    DO i = 1 , ndades+1
	    t(i) = a + dble(i-1)*h
	    WRITE(10,"(F20.14,2x,F20.14,2x,F20.14,2x,F20.14)") t(i), ekin(p(i)) + epot(theta(i))
    END DO


    ! ndades = 1000

    DEALLOCATE(p,theta,t)
    WRITE(10,"(/,A,/)") "#Resultats del mètode d'Euler d'ordre 2 per φ(0) = 2.87 , φ'(0) = 0 per ndades = 1000"

    ndades = 1000
    a = 0.D0 
    b = 11.D0*Tn
    h = abs(a-b)/ndades

    ALLOCATE(p(ndades+1),theta(ndades+1),t(ndades+1))
    CALL Euler_ordre2(theta,p,0.D0,11.D0*Tn,0.D0,2.87D0,ndades,funcio1,funcio2)

    WRITE(10,"(/,A,/)") "#Resultats del mètode d'Euler d'ordre 2: Etotal(t) per φ(0) = 2.87 , φ'(0) = 0 per ndades = 1000"
    DO i = 1 , ndades+1
	    t(i) = a + dble(i-1)*h
	    WRITE(10,"(F20.14,2x,F20.14,2x,F20.14,2x,F20.14)") t(i), ekin(p(i)) + epot(theta(i))
    END DO


    ! ndades = 20000

    DEALLOCATE(p,theta,t)
    WRITE(10,"(/,A,/)") "#Resultats del mètode d'Euler d'ordre 2 per a φ(0) = 2.87 , φ'(0) = 0 per ndades = 20000"

    ndades = 20000
    a = 0.D0 
    b = 11.D0*Tn
    h = abs(a-b)/ndades

    ALLOCATE(p(ndades+1),theta(ndades+1),t(ndades+1))
    CALL Euler_ordre2(theta,p,0.D0,11.D0*Tn,0.D0,2.87D0,ndades,funcio1,funcio2)

    WRITE(10,"(/,A,/)") "#Resultats del mètode d'Euler d'ordre 2: Etotal(t) per φ(0) = 2.87 , φ'(0) = 0 per ndades = 20000"
    DO i = 1 , ndades+1
	    t(i) = a + dble(i-1)*h
	    WRITE(10,"(F20.14,2x,F20.14,2x,F20.14,2x,F20.14)") t(i), ekin(p(i)) + epot(theta(i))
    END DO

    CLOSE(10)
	CALL system("gnuplot -p scriptP7.gnu")

END PROGRAM



!-------------------- SUBRUTINES -----------------------------

SUBROUTINE Euler_normal(theta,p,a,b,p0,theta0,ndades,funcio1,funcio2)
	IMPLICIT NONE
	DOUBLE PRECISION:: a,b,p0,theta0,h,p(ndades+1),theta(ndades+1),funcio1,funcio2, t(ndades+1)  !theta1,p1
	INTEGER:: i, ndades

	h = abs(a-b)/ndades

	theta(1) = theta0
	p(1) = p0
	
	DO i = 1, ndades+1
		t(i) = a + dble(i-1)*h
		IF (i.GT.1) THEN
			theta(i) = theta(i-1) + h*funcio2(p(i-1))
			p(i) = p(i-1) + h*funcio1(theta(i-1))
		END IF
        WRITE(10,'(F20.14,2x,F20.14,2x,F20.14)') t(i), theta(i), p(i)
	END DO
END SUBROUTINE


SUBROUTINE Euler_ordre2(theta,p,a,b,p0,theta0,ndades,funcio1,funcio2)
	IMPLICIT NONE
	DOUBLE PRECISION:: a,b,p0,theta0,h,funcio1,funcio2
	DOUBLE PRECISION:: p(ndades+1),theta(ndades+1), t(ndades+1)
	INTEGER:: i , ndades

	h = abs(a-b)/ndades

	theta(1) = theta0
	p(1) = p0
	
	DO i = 1, ndades+1
		t(i) = a + dble(i-1)*h
		IF (i.GT.1) THEN
			theta(i) = theta(i-1) + (h/3.D0) * funcio2(p(i-1)) + ((2.D0*h)/3.D0) * funcio2(p(i-1)+(3.D0/4.D0)*h*funcio1(theta(i-1)))
			p(i) = p(i-1) + (h/3.D0) * funcio1(theta(i-1)) + (2.D0*h)/3.D0 * funcio1(theta(i-1)+(3.D0/4.D0)*h*funcio2(p(i-1)))
		END IF
		WRITE(10,'(F20.14,2x,F20.14,2x,F20.14)') t(i), theta(i), p(i)
	END DO 
	
END SUBROUTINE
		
!-------------Apartat a----------------------
DOUBLE PRECISION FUNCTION funcio3(x)
	IMPLICIT NONE 
	DOUBLE PRECISION:: x, g = 10.44D0, l  = 1.07D0

	funcio3 = -g/l*x
	
	RETURN
END FUNCTION funcio3

	
DOUBLE PRECISION FUNCTION funcio2(x)
	IMPLICIT NONE 
	DOUBLE PRECISION:: x    !Com estem realitzant petites oscil·laciones podem aproximar sin(x) a x. 

	funcio2 = x
	RETURN
END FUNCTION funcio2

!-------------Apartat b-------------------------
DOUBLE PRECISION FUNCTION funcio1(x)
	IMPLICIT NONE 
	DOUBLE PRECISION :: x, g = 10.44D0, l  = 1.07D0

	funcio1 = -(g/l)*sin(x)
	
	RETURN
END FUNCTION funcio1

!------------Apartat c-----------------------------
DOUBLE PRECISION FUNCTION ekin(x)
	IMPLICIT NONE 
	DOUBLE PRECISION :: x, m = 0.98D0, l = 1.07D0
	ekin = (1./2.)*m*(x**2)*l**2
	
	RETURN
END FUNCTION ekin

DOUBLE PRECISION FUNCTION epot(x)
	IMPLICIT NONE 
	DOUBLE PRECISION:: x, m = 0.98D0, l  = 1.07D0, g = 10.44D0

	epot = - m*g*l*cos(x)
	
	RETURN
END FUNCTION epot



!Al fer les figures alguna cosa he fet malament i intentant trobar l'error al codi (de gnuplot) només m'ha donat temps a fer la primera figura. Disculpeu. 