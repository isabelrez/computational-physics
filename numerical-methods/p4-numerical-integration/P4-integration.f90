PROGRAM P4_24_25_c
        
    IMPLICIT NONE
    INTEGER :: m 
    EXTERNAL:: YKohoutek
    DOUBLE PRECISION :: a, b, xa, xb, YKohoutek, h, At, As  !(Apartat a)
    DOUBLE PRECISION :: area, pi, errorT, errorS  !(Apartat b)
    DOUBLE PRECISION :: Tma, Tmb, Am, error  !(Apartat c)
        
        
    !Definim les variables "a" i "b" que necessiten varies subrutines i, per tant, les fiquem en un bloc COMMON:
    COMMON/dades/a,b,pi
    a = 508.633
    b = 429.074
    pi=4*atan(1.0d0)
    
        
    !APARTAT A: Calcular la integral (àrea) fent servir el mètode dels Trapezis i Simpson:

    !!Definim els límits d'integració:        
    xb=(7./2.)*b
    xa=3.*b

    !Anem a crear un fitxer per guardar els resultats obtinguts en tots els apartats:
    OPEN(1, file='P4-24-25-c-res.dat')

    WRITE(1,*) '# Funció YKohoutek'
    WRITE(1,'(/,A,/)') '#Apartat a'
    WRITE(1,*) " # h                     Resultat Trapezis:               Resultat Simpson:"

    !Fem un bucle per calcular la integral seguint el dos mètodes pels diferents valors de "m" donats:       
    DO m=2,20
        h=abs(xa-xb)/(2**m)
        CALL metodetrapezis(xa,xb,m,YKohoutek,At)
        CALL metodesimpson(xa,xb,m,YKohoutek,As)

        WRITE(1,'(E23.14, 3X, E23.20, 3X, E21.14)') h, At, As   !Escribim els resultats obtinguts en el nostre fitxer.

    ENDDO

    !APARTAT B: Estudar la variació de l'error del càlcul de l'àrea amb la longitud dels subintervals h.
    WRITE(1,'(/,A,/)') '#Apartat b'
    WRITE(1,*) " # h                     Resultat Trapezis:               Resultat Simpson:"

    area=a*b*(3.0d0*sqrt(3.0d0)+2.0d0*pi)/24.0d0   !Calculem el valor de l'àrea.

    !De nou amb un bucle calculem els valors de la integral amb el mètode de trapezis i Simpson.
    !Anem a comparar la diferència entre el resultat que ofereix la integral i l'àrea de l'enunciat per obtenir l'error.
        
    DO m=2,20

        h=abs(xa-xb)/(2**m)
        CALL metodetrapezis(xa,xb,m,YKohoutek,At)    !Truquem a les funcions
        errorT=abs(area-At)                            !Calculem el valor absolut de l'error
        CALL metodesimpson(xa,xb,m,YKohoutek,As)
        errorS=abs(area-As)

        WRITE(1,'(E23.14, 3X, E23.14, 3X, E23.14)') h, errorT, errorS   !Escrivim els resultats en el fitxer

    ENDDO

    !APARTAT C: Combinar els resultats anteriors obtinguts al mètode de trapezis per obtenir estimacions d'ordre superior 
    write(1,'(/,A,/)') '#Apartat c:'
    WRITE(1,*) " # hm                   Am:                Error (Simpson):"

    DO m=2,19

        h=abs(xa-xb)/(2**m)
        CALL metodetrapezis(xa,xb,m,YKohoutek,At)
        CALL metodetrapezis(xa,xb,m+1,YKohoutek,As)
            
        Am=(4.*Tmb-Tma)/3.
        error=abs(area-Am)

        write(1,'(E23.14, 3X, E20.14, 3X, E17.14)') h, Am, error   !Escrivim els resultats en el fitxer.
    END DO

    CLOSE(1)

END PROGRAM P4_24_25_c
        
!Funció YKouhoutek(x) de l'òrbita del cometa: 

DOUBLE PRECISION FUNCTION YKohoutek(x)    !Ens garantim que la funció tingui double precission.
    IMPLICIT NONE
    DOUBLE PRECISION :: x,a,b,pi        
    COMMON/dades/a,b,pi             !Truquem les variables definides prèviament i emmagetzamades en un bloc common

    YKohoutek=a*sqrt(1.0d0-(((x-3.0d0*b)**2)/b**2))    !Definim la funció.
            
    RETURN

END FUNCTION

!Subrutina del mètode dels trapezis composats:

SUBROUTINE metodetrapezis(xa,xb,m,YKohoutek,At)

    IMPLICIT NONE
    EXTERNAL :: YKohoutek
    DOUBLE PRECISION :: xa, xb, integral, YKohoutek, At, h, f0, fn, fi, xi, suma   !Definim els paràmetres emprats.
    INTEGER :: i, int, m

    
    !Definim les variables "interval" i "h" 
    int = 2**m
    h = abs(xa-xb)/int

    !Iniciem el recompte del resultat:
    At = 0.0d0
       
    !Fem un sumatori per calcular la resta de punts intermigs: 
    DO i = 1, (int-1)
        xi = xa + i*h
        At = At + h*YKohoutek(xi)
    END DO
    At = (YKohoutek(xa) + YKohoutek(xb)) * (h/2.0d0)    !Sumem els extrems de la funció.
    RETURN

END SUBROUTINE

!Subrutina pel mètode de Simpson composat:
SUBROUTINE metodesimpson(xa,xb,m,YKohoutek,As)

    IMPLICIT NONE
	EXTERNAL :: YKohoutek
    DOUBLE PRECISION :: xa, xb, YKohoutek, As, h, xi, xi0, xin, suma  !Definim els paràmetres emprats.
    INTEGER :: m,int,i

	int=2**m
	suma=0.0d0		
    h=abs(xa-xb)/int		       
	
    !El mètode de Simpson es calcula considerant paquets de 3 nombres. Per tant, l'interval s'ha de recòrrer de 2 en 2 i acabar en int-2.

    DO i=0,int-2,2
	    xi=i*h+xa
		xi0=(i+1)*h+xa
		xin=(i+2)*h+xa
		suma = suma + (YKohoutek(xi)+4.d0*YKohoutek(xi0)+YKohoutek(xin))
	ENDDO
    As = suma*(h/3.0d0)
    RETURN

END SUBROUTINE

!Resposta al apartat c: La convergència és millor pel mètode Simpson.


!NOTES: 
!no sé perquè al apartat a, al fitxer no es visualitza els resultats pel mètodes dels Trapezis. Les primeres vegades que compilava el sistema si apareixien.
!No m'ha donat temps a fer la figura 2. Disculpeu.