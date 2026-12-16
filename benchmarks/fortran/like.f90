! Like-for-like trace kernels with the outputs of the Julia package (a, u, s; x and y),
! plus scalar (a, s) variants with a vectorized cosine.
module kern
  use iso_c_binding
  implicit none
  interface
    subroutine vvcos(y, x, n) bind(c, name='vvcos')
      import; real(c_double) :: y(*), x(*); integer(c_int) :: n
    end subroutine
    subroutine vvsincos(s, c, x, n) bind(c, name='vvsincos')
      import; real(c_double) :: s(*), c(*), x(*); integer(c_int) :: n
    end subroutine
  end interface
contains
  ! oscillators outside, times inside (order of noise_TAI.f), 6 outputs, scalar sincos
  subroutine six_fortran_order(M, N, dt, term, o)
    integer, intent(in) :: M, N
    real(8), intent(in) :: dt, term(8, M)
    real(8), intent(inout) :: o(N, 6)
    integer :: k, i
    real(8) :: x, s, c
    do k = 1, M
      do i = 1, N
        x = term(1,k) * ((i-1)*dt) + term(2,k)
        s = sin(x); c = cos(x)
        o(i,1) = o(i,1) + c*term(3,k); o(i,2) = o(i,2) + c*term(4,k)
        o(i,3) = o(i,3) + s*term(5,k); o(i,4) = o(i,4) + s*term(6,k)
        o(i,5) = o(i,5) + c*term(7,k); o(i,6) = o(i,6) + c*term(8,k)
      end do
    end do
  end subroutine
  ! times outside, oscillators inside (order of the package), 6 outputs
  subroutine six_julia_order(M, N, dt, term, o)
    integer, intent(in) :: M, N
    real(8), intent(in) :: dt, term(8, M)
    real(8), intent(inout) :: o(N, 6)
    integer :: k, i
    real(8) :: x, s, c, t, a1, a2, a3, a4, a5, a6
    do i = 1, N
      t = (i-1)*dt
      a1=0; a2=0; a3=0; a4=0; a5=0; a6=0
      do k = 1, M
        x = term(1,k)*t + term(2,k)
        s = sin(x); c = cos(x)
        a1 = a1 + c*term(3,k); a2 = a2 + c*term(4,k)
        a3 = a3 + s*term(5,k); a4 = a4 + s*term(6,k)
        a5 = a5 + c*term(7,k); a6 = a6 + c*term(8,k)
      end do
      o(i,1)=a1; o(i,2)=a2; o(i,3)=a3; o(i,4)=a4; o(i,5)=a5; o(i,6)=a6
    end do
  end subroutine
  ! oscillators outside, blocks of times inside, vectorized sincos from Accelerate (stand-in for MKL/SVML)
  subroutine six_accel(M, N, dt, term, o)
    integer, intent(in) :: M, N
    real(8), intent(in) :: dt, term(8, M)
    real(8), intent(inout) :: o(N, 6)
    integer, parameter :: B = 512
    integer :: k, i, i0, nb
    real(8) :: x(B), s(B), c(B)
    do i0 = 0, N-1, B
      nb = min(B, N-i0)
      do k = 1, M
        do i = 1, nb
          x(i) = term(1,k) * ((i0+i-1)*dt) + term(2,k)
        end do
        call vvsincos(s, c, x, nb)
        do i = 1, nb
          o(i0+i,1) = o(i0+i,1) + c(i)*term(3,k); o(i0+i,2) = o(i0+i,2) + c(i)*term(4,k)
          o(i0+i,3) = o(i0+i,3) + s(i)*term(5,k); o(i0+i,4) = o(i0+i,4) + s(i)*term(6,k)
          o(i0+i,5) = o(i0+i,5) + c(i)*term(7,k); o(i0+i,6) = o(i0+i,6) + c(i)*term(8,k)
        end do
      end do
    end do
  end subroutine
  ! scalar acceleration and displacement as noise_TAI.f, full-length vectorized cosine
  subroutine two_accel(M, N, dt, term, o)
    integer, intent(in) :: M, N
    real(8), intent(in) :: dt, term(8, M)
    real(8), intent(inout) :: o(N, 6)
    integer :: k, i
    real(8), allocatable :: x(:), c(:)
    allocate(x(N), c(N))
    do k = 1, M
      do i = 1, N
        x(i) = term(1,k) * ((i-1)*dt) + term(2,k)
      end do
      call vvcos(c, x, N)
      do i = 1, N
        o(i,1) = o(i,1) + c(i)*term(3,k); o(i,5) = o(i,5) + c(i)*term(7,k)
      end do
    end do
  end subroutine
end module

program like
  use kern
  implicit none
  integer :: M, N, rep, w, k
  integer(8) :: t0, t1, rate
  real(8) :: best, dt, rnd(3)
  real(8), allocatable :: term(:,:), o(:,:)
  character(32) :: arg
  character(20) :: nm(4) = [character(20) :: 'six, osc outside', 'six, time outside', 'six, Accelerate', 'a+s, Accelerate']
  real(8), parameter :: pi = 4d0*atan(1d0)
  call get_command_argument(1, arg); read(arg,*) M
  call get_command_argument(2, arg); read(arg,*) N
  dt = 1d-4
  allocate(term(8,M), o(N,6))
  do k = 1, M
    call random_number(rnd)
    term(1,k) = 2*pi*(20 + 1005*rnd(1)); term(2,k) = 2*pi*rnd(2)
    term(3,k) = cos(2*pi*rnd(3)); term(4,k) = sin(2*pi*rnd(3))
    term(5:6,k) = term(3:4,k)/term(1,k); term(7:8,k) = -term(3:4,k)/term(1,k)**2
  end do
  do w = 1, 4
    best = huge(1d0)
    do rep = 1, 5
      o = 0
      call system_clock(t0, rate)
      select case (w)
        case (1); call six_fortran_order(M,N,dt,term,o)
        case (2); call six_julia_order(M,N,dt,term,o)
        case (3); call six_accel(M,N,dt,term,o)
        case (4); call two_accel(M,N,dt,term,o)
      end select
      call system_clock(t1)
      best = min(best, dble(t1-t0)/rate)
    end do
    print '(A,A,A,I6,A,I8,A,F8.3,A,ES12.4)', '  ', nm(w), ' M=', M, ' N=', N, '  ', best*1d9/M/N, ' ns/(M N)   chk', sum(o**2)
  end do
end program
