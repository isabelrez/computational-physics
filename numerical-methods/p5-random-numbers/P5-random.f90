!Isabel Rodríguez Moreno

!Sóc del grup de pràctiques B2B (dimarts a la tarda)
!però el coordinador ha estat informat d'un canvi de grup de forma puntual. 

PROGRAM practica5

	IMPLICIT NONE
	EXTERNAL funcio, g

    !Condicions inicials del sistema:
	
	INTEGER :: ndades, i, nbox, nali = 0, nalf = 20470671    !inicialitzar els nombres aleatoris amb el meu NIUB.
	DOUBLE PRECISION :: cotasup, xhigh, xlow, xlam
	DOUBLE PRECISION :: xmitja = 0.0d0, xvar=0.0d0, xdesv_est=0.0d0
	DOUBLE PRECISION, dimension(:), allocatable :: numeros, xhis, vhis, errhis, xnumexpo, xnumgauss
	DOUBLE PRECISION :: boxsize, integral, pi, funcio, L, resultat, sigma = 3.0d0
	DOUBLE PRECISION :: g, resultat1, mu
	CALL SRAND(nalf)
	
	!APARTAT 1 a: Generar histograma normalitzat
	!comentari: les barres d'error crec que em surten massa grans.

    !Introduim les condicions inicials i creem el vector i l'histograma.
	
	OPEN(10,file="P5-24-25-res.dat")

	L = 4.0d0
    pi = 4.0d0*ATAN(1.0d0)
	ndades = 50000
	nbox = 100
	xlow = -L*pi
	xhigh = L*pi
	cotasup = L*pi

	allocate(numeros(ndades),xhis(nbox),vhis(nbox),errhis(nbox))
	CALL acceptarebuig(ndades,numeros,xlow,xhigh,cotasup,funcio)
	CALL histograma(ndades,numeros,xlow,xhigh,nbox,xhis,vhis,errhis,boxsize,nali)

	IF (nali.NE.0) THEN
	    WRITE(*,*) "Error a l'histograma, el primer nombre aleatori=", nali
	    STOP
	END IF

	WRITE(10,"(/,A18,/)") "Valors de l'histograma"

	DO i = 1, nbox
	    WRITE(10,"(F20.14,F20.14,F20.14)") xhis(i),vhis(i),errhis(i)
	ENDDO


	!APARTAT 1 b: Calcular la probabilitat de trobar l'electró entre x pertanyent a [-L/pi,Lpi/2] amb 
    !Simpson i 3^12 intervals.
	
	WRITE(10,"(/,A16,/)") "Valor de la integral"
	CALL simpsontresvuit(xlow,xhigh/2.0d0,12,funcio,resultat)
	CALL simpsontresvuit(xlow,xhigh,12,funcio,resultat1)
	WRITE(10,"(F20.14,F20.14)") resultat, resultat1

	
	!APARTAT 2 a: Histograma normalitzat per xlow = -3σ xhigh = 3σ per g(x) a partir la subrutina de box-muller.
	!20000 possibles valors de la posició de l'àtom.
	
	deallocate(xhis,vhis,errhis)
	
	ndades = 20000
	nbox = 100
	mu = 0.0d0
	
	allocate(xnumgauss(ndades),xhis(nbox),vhis(nbox),errhis(nbox))
	
	WRITE(10,"(/,A18,/)") "Metodo box-muller"
	
	CALL box_muller(xnumgauss,mu,sigma,ndades)
	CALL histograma(ndades,xnumgauss,-4.0d0*sigma,4.0d0*sigma,nbox,xhis,vhis,errhis,boxsize,nali)

	IF (nali.NE.0) THEN
	    WRITE(*,*) "Error a l'histograma, el primer nombre aleatori=",nali
	    STOP
	END IF
	
	WRITE(10,"(/,A18,/)") "Valors de l'histograma"

	DO i = 1, nbox
	    WRITE(10,"(F20.14,F20.14,F20.14)") xhis(i),vhis(i),errhis(i)
	ENDDO
	CLOSE(10)

END PROGRAM practica5


!A continuació apareixen les subrutines emprades al programa:  

SUBROUTINE acceptarebuig(ndades,numeros,xlow,xhigh,cotasup,funcio)
	IMPLICIT NONE
	INTEGER :: ndades, i = 1
	DOUBLE PRECISION :: numeros(ndades), xlow, xhigh, cotasup, x1, x2, x
	DOUBLE PRECISION :: p, f, mitja=0.0d0, var=0.0d0, desv_est=0.0d0, funcio
		
	DO WHILE (i.LE.ndades)	
		x1 = rand()
		x2 = rand()

		x = (xhigh - xlow)*x1 + xlow
		p = cotasup*x2
		f = funcio(x)

		IF (f.GE.p) THEN
			numeros(i) = x
			i=i+1
		END IF

	END DO
		
	DO i = 1,ndades
		mitja = mitja + numeros(i)/dble(ndades)
	END DO
		
	DO i = 1,ndades
		f = funcio(f)
		var = var + (numeros(i)-mitja)**2/dble(ndades)
	END DO
		
	desv_est = dsqrt(var)

	WRITE(10,"(A14,/)") "Accepta - rebuig"
	WRITE(10,"(F17.14,2x,F17.14,2x,F17.14)") mitja, var, desv_est

END SUBROUTINE acceptarebuig

SUBROUTINE histograma(ndata,xdata,xa,xb,nbox,xhis,vhis,errhis,boxsize,nali) 
	IMPLICIT NONE
	INTEGER :: ndata,nbox,i,ibox,nali,icount
	DOUBLE PRECISION :: xdata(ndata),xa,xb,boxsize,xhis(nbox),vhis(nbox),errhis(nbox)
		
	IF (xa.GE.xb) THEN
	   	nali = 1
	   	RETURN
	END IF
	boxsize=(xb-xa)/nbox
	icount=0
	DO i=1, nbox
		vhis(i)=0
		errhis(i)=0
	ENDDO

	!Compilem amb les dades de la base.
	DO i=1,ndata

	!Comprobem si les dades es troben dins el rang xa, xb.
	IF ((xdata(i).GE.xa).AND.(xdata(i).LE.xb)) THEN 
		ibox=INT((xdata(i)-xa)/boxsize)+1
	    vhis(ibox)=vhis(ibox)+1
	    icount=icount+1
	END IF
	ENDDO

	IF (icount.EQ.0) THEN
	    nali=2
	    RETURN
	END IF
	nali=0
	WRITE(*,*) 'acceptat:',icount, 'fora de:', ndata
	DO i=1, nbox

	!valor central del "bar":
	    xhis(i)=xa+boxsize/2.0d0 +(i-1)*boxsize
	!errobar: desviació estàndard del binomic corresponent:
		errhis(i)=SQRT(vhis(i)/icount*(1.0d0-vhis(i)/icount))/boxsize/SQRT(DBLE(icount))
	!valor normalitzat del "bar":
		vhis(i)=vhis(i)/icount/boxsize
	ENDDO
END SUBROUTINE histograma
		

!Integral de la funció: funcio; a l'interval x1, x2 fent servir la regla de Simpson 3/8 amb 3^k intervals

SUBROUTINE simpsontresvuit(x1,x2,k,funcio,resultat)
	IMPLICIT NONE
	EXTERNAL funcio
       
    DOUBLE PRECISION :: x1, x2, h, resultat
    DOUBLE PRECISION :: xk, funcio
    DOUBLE PRECISION :: aux
    INTEGER :: i, k

    h = (x2 - x1) / 3.0d0**k
	resultat = funcio(x1) + funcio(x2)

    DO i = 1, 3**k - 1
 	    xk = x1 + h*REAL(i)
 	    IF (MOD(i,3).EQ.0) THEN
 	        resultat = resultat + 2.0d0*funcio(xk)
 	    ELSE
 	        resultat = resultat + 3.0d0*funcio(xk)
 	    ENDIF
    END DO
    resultat = (3.0d0/8.0d0)*h*resultat

END SUBROUTINE simpsontresvuit

!Com aquesta pràctica no compta nota he decidit provar i fer simpson 3/8
!ja que ho demana l'enunciat i així practicar de cara a futures pràctiques o l'examen final.


SUBROUTINE box_muller(x,mu,sigma,ndades)
	IMPLICIT NONE
	INTEGER :: ndades,i
	DOUBLE PRECISION, dimension(ndades) :: x
	DOUBLE PRECISION :: mu,sigma,r,phi, pi = 4.0d0*ATAN(1.0d0)

	DO i=1,ndades,2
	    r = dsqrt(-2.d0*dlog(dble(rand())))
		phi = 2.d0*pi*dble(rand())

		x(i) = mu + r*dcos(phi)*sigma
		x(i+1) = mu + r*dsin(phi)*sigma
	END DO
END SUBROUTINE box_muller

!FUNCIONS 

DOUBLE PRECISION FUNCTION funcio(x)
	
	DOUBLE PRECISION :: x, L

	funcio = (SIN(x/4.0d0))**2/(4.0d0*pi)

	RETURN		
    
END FUNCTION
		
DOUBLE PRECISION FUNCTION g(x)
	
	DOUBLE PRECISION :: x, sigma = 3.0d0
	DOUBLE PRECISION, PARAMETER :: pi = 4.0d0*ATAN(1.0d0)
	DOUBLE PRECISION, PARAMETER :: e = exp(1.0d0)
		
	g = (e**(-x**2/(2.0d0*sigma**2)))/(SQRT(2.0d0*pi*sigma**2))
			
	RETURN

END FUNCTION
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
