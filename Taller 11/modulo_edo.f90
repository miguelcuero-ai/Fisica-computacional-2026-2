
module edo
  implicit none
  real(8), parameter :: g  = 9.81d0          ! gravedad [m/s^2]
  real(8), parameter :: vt = 50.0d0          ! velocidad terminal [m/s]
contains

  real(8) function f(t, v)
    real(8), intent(in) :: t, v
    f = g*(1.0d0 - v**2/vt**2)
  end function f

  ! metodo = 1: Euler, 2: RK2, 3: RK4
  real(8) function paso(metodo, t, v, h)
    integer, intent(in) :: metodo
    real(8), intent(in) :: t, v, h
    real(8) :: k1, k2, k3, k4

    k1 = f(t, v)
    select case (metodo)
    case (1)
       paso = v + h*k1
    case (2)
       k2 = f(t + h/2, v + h/2*k1)
       paso = v + h*k2
    case (3)
       k2 = f(t + h/2, v + h/2*k1)
       k3 = f(t + h/2, v + h/2*k2)
       k4 = f(t + h, v + h*k3)
       paso = v + h/6*(k1 + 2*k2 + 2*k3 + k4)
    case default
       paso = v
    end select
  end function paso

  subroutine resolver(metodo, h, n, v0, t, v)
    integer, intent(in)  :: metodo, n
    real(8), intent(in)  :: h, v0
    real(8), intent(out) :: t(n+1), v(n+1)
    integer :: i

    t(1) = 0.0d0
    v(1) = v0
    do i = 1, n
       t(i+1) = h*dble(i)
       v(i+1) = paso(metodo, t(i), v(i), h)
    end do
  end subroutine resolver

end module edo
