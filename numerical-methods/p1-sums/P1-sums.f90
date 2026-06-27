PROGRAM Practica1
		 
	IMPLICIT NONE
	  
!Inputs:			
	INTEGER :: k,N
	  
!Outputs:	  
	REAL :: Pk,S,SASIM
	  
!Parameters:	  
		REAL :: e
		PARAMETER(e=exp(1.d0))  !e=2.718281828459045235360
	
!APARTADO 1

!Calcula el valor de Pk usando una k introducida por la consola
	
		PRINT*,"Apartado A"
	  
1		WRITE(*,*)"Escribe un número del 15 al 221:"
		READ(*,*,ERR=1) k
		
		IF((k.gt.221).or.(k.lt.15))THEN
		
			PRINT*,"Introduce un número dentro del intervalo indicado"
			GOTO 1

		ENDIF
	  
		Pk=(3./5.)*(k**2)+e+10*k
	  
		Write(*,2) Pk
2	  	FORMAT("Tu resultado es: ", f9.3)

		PRINT*,"Pulse una tecla cualquiera para continuar al Apartado 2"
		READ(*,*) 

!APARTADO 2

!Calcula la suma de pk de k=28 a k=65:
	
		PRINT*,"Apartado B"
	  
		CALL SUMA(28,65,S)
	  
		Write(*,2) S

		PRINT*,"Pulse una tecla cualquiera para continuar al Apartado 3"
		READ(*,*) 
		
!APARTADO 3

!Calcula la suma de pk de k=8 a k=N amb N=11+3n de N=11 hasta N=311:
	
	OPEN(3,FILE="P1-24-25-res1.dat")
		DO N=11,311,3
			CALL SUMA(8,N,S)
			WRITE(3,*) N,S
		ENDDO
	CLOSE(3)
		
!APARTADO 4

!Calcula la suma de pk de k=8 a k=N amb N=11+3n de N=11 hasta N=311 que se divide entre una función SASIM.
		
	OPEN(4,FILE="P1-24-25-res2.dat")
		DO N=11,311,3
		
			CALL SUMA(8,N,S)
			
			SASIM=(N**3)/(5.)  
			
			WRITE(4,*) N, S/SASIM
		ENDDO
	CLOSE(4)

	Write(*,*) "Código finalizado"

END 
		
	
!SUBRUTINA DEL APARTADO B

SUBROUTINE SUMA(M,N,S)
		
!Calcula la suma de todos los Pk desde k=N a k=M
		
	IMPLICIT NONE

!Inputs:
	INTEGER :: M,N,i
		
!Outputs:
	REAL :: S,Pk
		
!Parameters:	  
	REAL :: e
	PARAMETER(e=2.718281828459045235360)
		
	S=0
		
	DO i=M,N
		
		Pk=(3./5.)*(i**2)+e+10*i
			
		S=S+Pk
			
	ENDDO
		
END

