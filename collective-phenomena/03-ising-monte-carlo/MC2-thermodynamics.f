  !MC2
  !  Càlcul de magnituds termodinàmiques del model d'Ising 2D
  !  mitjançant l'algoritme de Metropolis.
  !
  !  En aquest programa:
  !   - Es fixa una temperatura T
  !   - Es fan simulacions amb diverses llavors (NSEED)
  !   - Es descarten MCINI passos de termalització
  !   - Es prenen mesures cada MCD passos
  !   - Es calculen mitjanes i fluctuacions
  !
  !  El generador de nombres aleatoris utilitzat és el
  !  Mersenne Twister (mt19937ar), inclòs al final del fitxer
  !  exactament igual que a MC1-2.f
  !


program MC2

  implicit none

  integer, parameter :: dp = kind(1.d0)
  double precision :: genrand_real2


  ! ---------------- Paràmetres entrada ----------------
  integer :: L, MCTOT, MCINI, MCD, NSEED
  real(dp) :: TEMP

  ! ---------------- Variables del sistema ----------------
  integer :: N
  integer, allocatable :: S(:,:)
  integer :: i, j, ip, im, jp, jm
  integer :: imc, iseed
  integer :: seed0, seed

  ! ---------------- Magnituds físiques ----------------
  real(dp) :: ene, mag, dE, acc
  real(dp) :: W(-8:8)

  ! ---------------- Acumuladors ----------------
  real(dp) :: SUM, SUME, SUME2
  real(dp) :: SUMM, SUMM2, SUMAM

  real(dp) :: VARE, VARM
  real(dp) :: Ebar, Mbar, Mabbar, M2bar
  real(dp) :: Cv, Chi

  ! ---------------- Entrada per línia de comandes ----------------
  character(len=32) :: sL, sTEMP, sMCTOT, sMCINI, sMCD, sNSEED, sSEED0

  ! ---------------- Altres ----------------
  integer :: ios
  character(len=200) :: NOM
  real :: t1, t2
  character(len=30) :: data

  ! ============================================================
  !  LECTURA ARGUMENTS
  ! ============================================================

  call getarg(1, sL)
  call getarg(2, sTEMP)
  call getarg(3, sMCTOT)
  call getarg(4, sMCINI)
  call getarg(5, sMCD)
  call getarg(6, sNSEED)
  call getarg(7, sSEED0)

  if (len_trim(sL)==0 .or. len_trim(sTEMP)==0 .or. len_trim(sMCTOT)==0 .or. &
      len_trim(sMCINI)==0 .or. len_trim(sMCD)==0 .or. len_trim(sNSEED)==0) then
     write(*,*) 'Ús: ./MC2.exe L TEMP MCTOT MCINI MCD NSEED [SEED0]'
     stop
  end if

  read(sL,*) L
  read(sTEMP,*) TEMP
  read(sMCTOT,*) MCTOT
  read(sMCINI,*) MCINI
  read(sMCD,*) MCD
  read(sNSEED,*) NSEED

  if (len_trim(sSEED0)==0) then
     seed0 = 234567
  else
     read(sSEED0,*) seed0
  end if

  ! ============================================================
  !  INICIALITZACIONS
  ! ============================================================

  N = L*L
  allocate(S(L,L))

  ! Taula de probabilitats de Metropolis
  do i = -8, 8
     W(i) = exp( - real(i,dp) / TEMP )
  end do

  ! Inicialització acumuladors
  SUM   = 0.d0
  SUME  = 0.d0
  SUME2 = 0.d0
  SUMM  = 0.d0
  SUMM2 = 0.d0
  SUMAM = 0.d0

  call cpu_time(t1)

  ! ============================================================
  !  BUCLE SOBRE LLAVORS
  ! ============================================================

  do iseed = 1, NSEED

     seed = seed0 + iseed - 1
     call init_genrand(seed)

     ! Configuració inicial aleatòria
     do i = 1, L
        do j = 1, L
           if (genrand_real2() < 0.5d0) then
              S(i,j) = 1
           else
              S(i,j) = -1
           end if
        end do
     end do

     ! Energia i magnetització inicials
     ene = energia(S, L)
     mag = magnetitzacio(S, L)

     ! ============================================================
     !  MONTE CARLO
     ! ============================================================

     do imc = 1, MCTOT

        i = int(genrand_real2()*L) + 1
        j = int(genrand_real2()*L) + 1

        ip = i+1; if (ip>L) ip=1
        im = i-1; if (im<1) im=L
        jp = j+1; if (jp>L) jp=1
        jm = j-1; if (jm<1) jm=L

        dE = 2.d0 * S(i,j) * ( S(ip,j) + S(im,j) + S(i,jp) + S(i,jm) )

        if (dE <= 0.d0) then
           acc = 1.d0
        else
           acc = W(int(dE))
        end if

        if (genrand_real2() < acc) then
           S(i,j) = -S(i,j)
           ene = ene + dE
           mag = mag + 2.d0*S(i,j)
        end if

        ! Mesures després de termalització
        if (imc > MCINI .and. mod(imc, MCD)==0) then
           SUM   = SUM   + 1.d0
           SUME  = SUME  + ene
           SUME2 = SUME2 + ene*ene
           SUMM  = SUMM  + mag
           SUMM2 = SUMM2 + mag*mag
           SUMAM = SUMAM + abs(mag)
        end if

     end do
  end do

  ! ============================================================
  !  MITJANES I MAGNITUDS FINALS
  ! ============================================================

  SUME  = SUME  / SUM
  SUME2 = SUME2 / SUM
  SUMM  = SUMM  / SUM
  SUMM2 = SUMM2 / SUM
  SUMAM = SUMAM / SUM

  VARE = SUME2 - SUME*SUME
  VARM = SUMM2 - SUMM*SUMM

  Ebar  = SUME  / real(N,dp)
  Mbar  = SUMM  / real(N,dp)
  Mabbar= SUMAM / real(N,dp)
  M2bar = SUMM2 / real(N,dp)**2

  Cv  = VARE / ( real(N,dp) * TEMP*TEMP )
  Chi = VARM / ( real(N,dp) * TEMP )

  ! ============================================================
  !  ESCRIPTURA DE RESULTATS
  ! ============================================================

  write(NOM,'("SIM-L",I0,"-TEMP",F5.3,"-MCTOT",I0,".res")') L, TEMP, MCTOT
  open(10, file=trim(NOM), status='replace')

  write(10,'(A)') '# L T <E>/N <|M|>/N Cv Chi'
  write(10,'(I6,1X,F8.4,1X,ES14.6,1X,ES14.6,1X,ES14.6,1X,ES14.6)') &
        L, TEMP, Ebar, Mabbar, Cv, Chi

  close(10)

  call cpu_time(t2)
  call fdate(data)

  write(*,*) trim(data)
  write(*,*) 'Temps CPU = ', t2-t1
  write(*,*) 'Fitxer escrit: ', trim(NOM)

contains

  ! ============================================================
  !  FUNCIONS AUXILIARS
  ! ============================================================

  real(dp) function energia(S, L)
    integer, intent(in) :: L
    integer, intent(in) :: S(L,L)
    integer :: i, j, ip, jp

    energia = 0.d0
    do i = 1, L
       ip = i+1; if (ip>L) ip=1
       do j = 1, L
          jp = j+1; if (jp>L) jp=1
          energia = energia - S(i,j)*( S(ip,j) + S(i,jp) )
       end do
    end do
  end function energia

  real(dp) function magnetitzacio(S, L)
    integer, intent(in) :: L
    integer, intent(in) :: S(L,L)
    integer :: i, j

    magnetitzacio = 0.d0
    do i = 1, L
       do j = 1, L
          magnetitzacio = magnetitzacio + S(i,j)
       end do
    end do
  end function magnetitzacio

end program MC2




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


