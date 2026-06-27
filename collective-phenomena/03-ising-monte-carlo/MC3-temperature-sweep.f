
  ! ============================================================
  !  MC3.f
  !
  !  Barrido en temperatura del model Ising 2D.
  !
  !  Aquest programa:
  !   - Rep un rang de temperatures [TMIN, TMAX]
  !   - Incrementa la temperatura amb un pas DT
  !   - Per a cada T executa una simulació Monte Carlo
  !   - Calcula <E>, <|M|>, C_v i χ
  !   - Escriu un fitxer .res per a cada temperatura
  !
  ! ============================================================
  
program MC3
implicit none

INTEGER (kind=2), dimension (:,:), allocatable :: S
integer*4 i, j

INTEGER (kind=4), dimension (:), allocatable:: PBC
real*8 W(-8:8)

integer*4 L, N

integer*4 IMC, MCTOT, IPAS, MCINI, MCD
integer*4 suma, DE !DE int perquè ara s'utilitza com a índex d'un vector 

real*8 genrand_real2, DELTA
integer*4 SEED, NSEED, ISEED

real*8 MAG, MAGNE, E, ENERG, TEMP, Tmin, Tmax, dT
real*8 SUM, SUME, SUME2, SUMM, SUMM2, SUMAM, VARE, VARM

character*128 NOM
character*32 sL, sMCTOT, sTmin, sTmax, sdT

real*4 TIME1, TIME2
character*30 DATE

! --------------- DADES ENTRADA ---------------
CALL GETARG(1 , sL)
CALL GETARG(2 , sTmin)
CALL GETARG(3 , sTmax)
CALL GETARG(4 , sdT)
CALL GETARG(5 , sMCTOT)
READ (sL,*) L
READ (sTmin,*) Tmin
READ (sTmax,*) Tmax
READ (sdT,*) dT
READ (sMCTOT,*) MCTOT

allocate(S(1:L,1:L))
allocate(PBC(0:L+1))

SEED=160703
NSEED=1

N = L*L 
MCINI=2000
MCD=20

! CPU inicial
CALL CPU_TIME(TIME1)

!Vector de les condicions periodiques de contorn
PBC(0)= L
do i = 1, L
    PBC(i) = i
end do
PBC(L+1)=1

Write(NOM,'("SIM-L",I0,"-MCTOT",I0)') L,MCTOT

open(UNIT=13,FILE=trim(NOM)//".res")
WRITE(13,'(A)') '# T  E_per_spin  absM_per_spin  Cv_per_spin  Chi_per_spin'


TEMP = TMin
do while (TEMP.le. TMax)
   
        do DE = -8,8
            W(DE) = dexp(-dfloat(DE)/ TEMP)
        end do

    SUM=0.0D0
    SUME=0.0D0
    SUME2=0.0D0
    SUMM=0.0D0
    SUMM2=0.0D0
    SUMAM=0.0D0

    do ISEED=1,NSEED,1
        ! --------------- Generació de la matriu spins ---------------
        open (12, file="P2-configuration.conf")
        call init_genrand(SEED + ISEED - 1)
        do i=1,L
            do j=1,L
                if (genrand_real2().lt.0.5D0) then
                    S(i,j)=1
                else
                    S(i,j)=-1
                endif
            enddo
            write(12,*) S(I,:)
        enddo
        close(12)

        MAG = MAGNE(S,L) !Magnetitzacio
        E =  ENERG(S, L, PBC) !Energia 

        ! --------------- Algorisme de METROPOLIS ---------------        
        do IMC=1, MCTOT
            do IPAS = 1,N
                i = floor(genrand_real2()*L)+1 
                j = floor(genrand_real2()*L)+1 
                suma = S(i,PBC(j + 1))+ S(i,PBC(j - 1))+S(PBC(i + 1),j)+ S(PBC(i - 1),j)
                DE = 2* S(i,j)*suma
                
                if (DE <= 0) then 
                        S(i,j) = - S(i,j)
                        E = E+DE
                else
                        DELTA = genrand_real2()
                        if (DELTA < W(DE)) then
                            S(i,j) = - S(i,j)
                            E = E+DE
                        end if           
                end if
            end do 

            if ((IMC.GT.MCINI).AND.(MCD*(IMC/MCD).EQ.IMC)) THEN !Si ya he pasado las MCINI primeras iteraciones y el paso IMC es un múltiplo de MCD
                MAG=MAGNE(S,L)

                SUM=SUM+1.0D0
                SUME=SUME+E
                SUME2=SUME2+E*E

                SUMM=SUMM+MAG
                SUMAM=SUMAM+ABS(MAG)
                SUMM2=SUMM2+MAG*MAG
            end if !IPAS
        end do !IMC 
    end do !ISEED

   ! --- mitjanes ---
SUME  = SUME  / SUM
SUME2 = SUME2 / SUM
SUMM  = SUMM  / SUM
SUMM2 = SUMM2 / SUM
SUMAM = SUMAM / SUM

! --- escriptura en fitxer (UNA línia per temperatura) ---
WRITE(13,'(5E20.10)') TEMP, &
     SUME  / dble(N), &
     SUMAM / dble(N), &
     (SUME2 - SUME*SUME) / (TEMP*TEMP*dble(N)), &
     (SUMM2 - SUMM*SUMM) / (TEMP*dble(N))


    TEMP = TEMP + DT
end do !TEMP

close(13)

! CPU final
CALL CPU_TIME(TIME2)
! Data i hora finales
CALL FDATE(DATE)
WRITE(*,*) DATE
WRITE(*,*) 'CPUTIME = ', TIME2 - TIME1

stop
end program MC3

!-----------------------------------------------------------------------
!     MAGNE: Funció que calcula la imantació instantànea
!-----------------------------------------------------------------------
REAL*8 FUNCTION MAGNE(S,L)
INTEGER*2 S(1:L,1:L)
INTEGER*4 I,J,L
REAL*8 MAG
MAG=0.0D0
DO I =1,L
    DO J=1,L
        MAG=MAG+S(i,j)
    ENDDO
ENDDO
MAGNE=MAG
RETURN
END FUNCTION MAGNE

!-----------------------------------------------------------------------
!     ENERG: Funció que mesura energia de la configuració spins
!       (problema de descorbadament --> condicions de contorn)
!-----------------------------------------------------------------------
REAL*8 FUNCTION ENERG(S,L, PBC)
INTEGER*2 S(1:L,1:L)
INTEGER*4 I,J,L
INTEGER*4 PBC(0:L+1)
REAL*8 E 
E = 0.0d0
DO I=1, L 
    DO J=1, L
        E = E - S(I,J) * S(PBC(I+1),J)   ! dalt
        E = E - S(I,J) * S(I,PBC(J+1))   ! dreta
    ENDDO
ENDDO
ENERG = E
RETURN
END FUNCTION ENERG



!  A C-program for MT19937, with initialization improved 2002/1/26.
!  Coded by Takuji Nishimura and Makoto Matsumoto.
!  Before using, initialize the state by using init_genrand(seed)  
!  or init_by_array(init_key, key_length).
!  Copyright (C) 1997 - 2002, Makoto Matsumoto and Takuji Nishimura,
!  All rights reserved.                          
!  Copyright (C) 2005, Mutsuo Saito,
!  All rights reserved.                          
!  Redistribution and use in source and binary forms, with or without
!  modification, are permitted provided that the following conditions
!  are met:
!    1. Redistributions of source code must retain the above copyright
!       notice, this list of conditions and the following disclaimer.
!
!    2. Redistributions in binary form must reproduce the above copyright
!       notice, this list of conditions and the following disclaimer in the
!       documentation and/or other materials provided with the distribution.
!    3. The names of its contributors may not be used to endorse or promote 
!       products derived from this software without specific prior written 
!       permission.
!  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
!  "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
!  LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
!  A PARTICULAR PURPOSE ARE DISCLAIMED.  IN NO EVENT SHALL THE COPYRIGHT OWNER OR
!  CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
!  EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
!  PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
!  PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
!  LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
!  NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
!  SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
!  Any feedback is very welcome.
!  http://www.math.sci.hiroshima-u.ac.jp/~m-mat/MT/emt.html
!  email: m-mat @ math.sci.hiroshima-u.ac.jp (remove space)
!-----------------------------------------------------------------------
!  FORTRAN77 translation by Tsuyoshi TADA. (2005/12/19)
!
!     ---------- initialize routines ----------
!  subroutine init_genrand(seed): initialize with a seed
!  subroutine init_by_array(init_key,key_length): initialize by an array
!     ---------- generate functions ----------
!  integer function genrand_int32(): signed 32-bit integer
!  integer function genrand_int31(): unsigned 31-bit integer
!  double precision function genrand_real1(): [0,1] with 32-bit resolution
!  double precision function genrand_real2(): [0,1) with 32-bit resolution
!  double precision function genrand_real3(): (0,1) with 32-bit resolution
!  double precision function genrand_res53(): (0,1) with 53-bit resolution
!  This program uses the following non-standard intrinsics.
!    ishft(i,n): If n>0, shifts bits in i by n positions to left.
!                If n<0, shifts bits in i by n positions to right.
!    iand (i,j): Performs logical AND on corresponding bits of i and j.
!    ior  (i,j): Performs inclusive OR on corresponding bits of i and j.
!    ieor (i,j): Performs exclusive OR on corresponding bits of i and j.
!-----------------------------------------------------------------------
!     initialize mt(0:N-1) with a seed
!-----------------------------------------------------------------------
      subroutine init_genrand(s)
      integer s
      integer N
      integer DONE
      integer ALLBIT_MASK
      parameter (N=624)
      parameter (DONE=123456789)
      integer mti,initialized
      integer mt(0:N-1)
      common /mt_state1/ mti,initialized
      common /mt_state2/ mt
      common /mt_mask1/ ALLBIT_MASK
      call mt_initln
      mt(0)=iand(s,ALLBIT_MASK)
      do 100 mti=1,N-1
        mt(mti)=1812433253* &
               ieor(mt(mti-1),ishft(mt(mti-1),-30))+mti
        mt(mti)=iand(mt(mti),ALLBIT_MASK)
  100 continue
      initialized=DONE
      return
      end
!-----------------------------------------------------------------------
!     initialize by an array with array-length
!     init_key is the array for initializing keys
!     key_length is its length
!-----------------------------------------------------------------------
      subroutine init_by_array(init_key,key_length)
      integer init_key(0:*)
      integer key_length
      integer N
      integer ALLBIT_MASK
      integer TOPBIT_MASK
      parameter (N=624)
      integer i,j,k
      integer mt(0:N-1)
      common /mt_state2/ mt
      common /mt_mask1/ ALLBIT_MASK
      common /mt_mask2/ TOPBIT_MASK
      call init_genrand(19650218)
      i=1
      j=0
      do 100 k=max(N,key_length),1,-1
        mt(i)=ieor(mt(i),ieor(mt(i-1),ishft(mt(i-1),-30))*1664525) &
                +init_key(j)+j
        mt(i)=iand(mt(i),ALLBIT_MASK)
        i=i+1
        j=j+1
        if(i.ge.N)then
          mt(0)=mt(N-1)
          i=1
        endif
        if(j.ge.key_length)then
          j=0
        endif
  100 continue
      do 200 k=N-1,1,-1
        mt(i)=ieor(mt(i),ieor(mt(i-1),ishft(mt(i-1),-30))*1566083941)-i
        mt(i)=iand(mt(i),ALLBIT_MASK)
        i=i+1
        if(i.ge.N)then
          mt(0)=mt(N-1)
          i=1
        endif
  200 continue
      mt(0)=TOPBIT_MASK
      return
      end
!-----------------------------------------------------------------------
!     generates a random number on [0,0xffffffff]-interval
!-----------------------------------------------------------------------
      function genrand_int32()
      integer genrand_int32
      integer N,M
      integer DONE
      integer UPPER_MASK,LOWER_MASK,MATRIX_A
      integer T1_MASK,T2_MASK
      parameter (N=624)
      parameter (M=397)
      parameter (DONE=123456789)
      integer mti,initialized
      integer mt(0:N-1)
      integer y,kk
      integer mag01(0:1)
      common /mt_state1/ mti,initialized
      common /mt_state2/ mt
      common /mt_mask3/ UPPER_MASK,LOWER_MASK,MATRIX_A,T1_MASK,T2_MASK
      common /mt_mag01/ mag01
      if(initialized.ne.DONE)then
        call init_genrand(21641)
      endif
      if(mti.ge.N)then
        do 100 kk=0,N-M-1
          y=ior(iand(mt(kk),UPPER_MASK),iand(mt(kk+1),LOWER_MASK))
          mt(kk)=ieor(ieor(mt(kk+M),ishft(y,-1)),mag01(iand(y,1)))
  100   continue
        do 200 kk=N-M,N-1-1
          y=ior(iand(mt(kk),UPPER_MASK),iand(mt(kk+1),LOWER_MASK))
          mt(kk)=ieor(ieor(mt(kk+(M-N)),ishft(y,-1)),mag01(iand(y,1)))
  200   continue
        y=ior(iand(mt(N-1),UPPER_MASK),iand(mt(0),LOWER_MASK))
        mt(kk)=ieor(ieor(mt(M-1),ishft(y,-1)),mag01(iand(y,1)))
        mti=0
      endif
      y=mt(mti)
      mti=mti+1
      y=ieor(y,ishft(y,-11))
      y=ieor(y,iand(ishft(y,7),T1_MASK))
      y=ieor(y,iand(ishft(y,15),T2_MASK))
      y=ieor(y,ishft(y,-18))
      genrand_int32=y
      return
      end
!-----------------------------------------------------------------------
!     generates a random number on [0,0x7fffffff]-interval
!-----------------------------------------------------------------------
      function genrand_int31()
      integer genrand_int31
      integer genrand_int32
      genrand_int31=int(ishft(genrand_int32(),-1))
      return
      end
!-----------------------------------------------------------------------
!     generates a random number on [0,1]-real-interval
!-----------------------------------------------------------------------
      function genrand_real1()
      double precision genrand_real1,r
      integer genrand_int32
      r=dble(genrand_int32())
      if(r.lt.0.d0)r=r+2.d0**32
      genrand_real1=r/4294967295.d0
      return
      end
!-----------------------------------------------------------------------
!     generates a random number on [0,1)-real-interval
!-----------------------------------------------------------------------
      function genrand_real2()
      double precision genrand_real2,r
      integer genrand_int32
      r=dble(genrand_int32())
      if(r.lt.0.d0)r=r+2.d0**32
      genrand_real2=r/4294967296.d0
      return
      end
!-----------------------------------------------------------------------
!     generates a random number on (0,1)-real-interval
!-----------------------------------------------------------------------
      function genrand_real3()
      double precision genrand_real3,r
      integer genrand_int32
      r=dble(genrand_int32())
      if(r.lt.0.d0)r=r+2.d0**32
      genrand_real3=(r+0.5d0)/4294967296.d0
      return
      end
!-----------------------------------------------------------------------
!     generates a random number on [0,1) with 53-bit resolution
!-----------------------------------------------------------------------
      function genrand_res53()
      double precision genrand_res53
      integer genrand_int32
      double precision a,b
      a=dble(ishft(genrand_int32(),-5))
      b=dble(ishft(genrand_int32(),-6))
      if(a.lt.0.d0)a=a+2.d0**32
      if(b.lt.0.d0)b=b+2.d0**32
      genrand_res53=(a*67108864.d0+b)/9007199254740992.d0
      return
      end
!-----------------------------------------------------------------------
!     initialize large number (over 32-bit constant number)
!-----------------------------------------------------------------------
      subroutine mt_initln
      integer ALLBIT_MASK
      integer TOPBIT_MASK
      integer UPPER_MASK,LOWER_MASK,MATRIX_A,T1_MASK,T2_MASK
      integer mag01(0:1)
      common /mt_mask1/ ALLBIT_MASK
      common /mt_mask2/ TOPBIT_MASK
      common /mt_mask3/ UPPER_MASK,LOWER_MASK,MATRIX_A,T1_MASK,T2_MASK
      common /mt_mag01/ mag01
!    TOPBIT_MASK = Z'80000000'
!    ALLBIT_MASK = Z'ffffffff'
!    UPPER_MASK  = Z'80000000'
!    LOWER_MASK  = Z'7fffffff'
!    MATRIX_A    = Z'9908b0df'
!    T1_MASK     = Z'9d2c5680'
!    T2_MASK     = Z'efc60000'
      TOPBIT_MASK=1073741824
      TOPBIT_MASK=ishft(TOPBIT_MASK,1)
      ALLBIT_MASK=2147483647
      ALLBIT_MASK=ior(ALLBIT_MASK,TOPBIT_MASK)
      UPPER_MASK=TOPBIT_MASK
      LOWER_MASK=2147483647
      MATRIX_A=419999967
      MATRIX_A=ior(MATRIX_A,TOPBIT_MASK)
      T1_MASK=489444992
      T1_MASK=ior(T1_MASK,TOPBIT_MASK)
      T2_MASK=1875247104
      T2_MASK=ior(T2_MASK,TOPBIT_MASK)
      mag01(0)=0
      mag01(1)=MATRIX_A
      return
      end


