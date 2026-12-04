module fourier
    implicit none
    real(8), parameter :: pi = 3.14159265358979323846d0
contains

    ! W(j,k) = exp(-2 pi i (j-1)(k-1) / n)
    subroutine matriz_dft(n, w)
        integer, intent(in) :: n
        complex(8), intent(out) :: w(n, n)
        integer :: j, k
        integer(8) :: m
        do k = 1, n
            do j = 1, n
                m = mod(int(j-1, 8) * int(k-1, 8), int(n, 8))
                w(j, k) = exp(cmplx(0.0d0, -2.0d0*pi*real(m, 8)/real(n, 8), kind=8))
            end do
        end do
    end subroutine matriz_dft

    ! xf = W x
    subroutine dft(n, x, xf)
        integer, intent(in) :: n
        complex(8), intent(in) :: x(n)
        complex(8), intent(out) :: xf(n)
        complex(8), allocatable :: w(:, :)
        allocate(w(n, n))
        call matriz_dft(n, w)
        xf = matmul(w, x)
        deallocate(w)
    end subroutine dft

    ! x = W^H xf / n
    subroutine idft(n, xf, x)
        integer, intent(in) :: n
        complex(8), intent(in) :: xf(n)
        complex(8), intent(out) :: x(n)
        complex(8), allocatable :: w(:, :)
        allocate(w(n, n))
        call matriz_dft(n, w)
        x = matmul(conjg(transpose(w)), xf) / real(n, 8)
        deallocate(w)
    end subroutine idft

end module fourier
