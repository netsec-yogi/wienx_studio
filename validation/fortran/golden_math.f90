! Reference values from the ORIGINAL WIEN2k routines (linked unmodified) for the Rust tests.
module radial
  include 'param.inc'
  real*8 :: a(nrad), b(nrad), ap(nrad), bp(nrad)
end module
module parallel
contains
  subroutine abort_parallel
    stop 1
  end subroutine
end module
subroutine outerr(a, b)
  character*(*) a, b
  print *, a, b
end subroutine

program golden
  use radial, only: a, b, ap, bp, nrad
  implicit none
  integer, parameter :: ltop = 10
  integer :: i, j, l, l1, l2, l3, m1, m2, n, nodes, irel, iz
  real*8 :: v(3, 6), x, fj(20), dj(20), rx(nrad), f(nrad), vr(nrad), s, dx, r0, z, eh, val, slo, gaunt
  real*8, parameter :: xs(12) = (/ 1d-4, 0.01d0, 0.05d0, 0.099d0, 0.11d0, 0.5d0, 1d0, 3.3d0, 7d0, 12.5d0, 15d0, 17.5d0 /)
  integer, parameter :: ns(9) = (/ 1, 2, 3, 4, 5, 6, 7, 8, 781 /)
  real*8, parameter :: zs(3) = (/ 1d0, 14d0, 79d0 /)
  complex*16 :: y((ltop + 1)**2)
  external gaunt
  v = reshape((/ 0d0,0d0,1d0, 0d0,0d0,-2d0, 1d0,0d0,0d0, 0.3d0,-0.7d0,0.2d0, -1.5d0,2.5d0,-4d0, 0d0,0d0,0d0 /), (/ 3, 6 /))
  open (10, file='ylm.txt')
  do i = 1, 6
    call ylm(v(1, i), ltop, y)
    do j = 1, (ltop + 1)**2
      write (10, '(3es25.16e3,i5,2es25.16e3)') v(:, i), j - 1, y(j)
    end do
  end do
  open (11, file='bessel.txt')
  do i = 1, 12
    x = xs(i)
    call sphbes(12, x, fj)
    call dvbes1(fj, dj, x, 1d0, 13)
    do l = 0, 12
      write (11, '(es25.16e3,i4,2es25.16e3)') x, l, fj(l + 1), dj(l + 1)
    end do
  end do
  open (12, file='gaunt.txt')
  do l1 = 0, 6
    do l2 = 0, 6
      do l3 = abs(l1 - l2), min(l1 + l2, 8), 2
        do m1 = -l1, l1
          do m2 = -l2, l2
            if (abs(m1 - m2) > l3) cycle
            write (12, '(6i4,es25.16e3)') l1, l2, l3, m1, m2, m1 - m2, gaunt(l1, l2, l3, m1, m2, m1 - m2)
          end do
        end do
      end do
    end do
  end do
  open (13, file='integral.txt')
  do i = 1, 9
    n = ns(i); r0 = 1d-4; dx = log(2.1d0/r0)/780
    do j = 1, n
      rx(j) = r0*exp(dx*(j - 1)); f(j) = rx(j)**2*exp(-1.3d0*rx(j))
    end do
    call charge(rx, dx, f, 1, n, s)
    write (13, '(i5,3es25.16e3)') n, r0, dx, s
  end do
  open (14, file='outwin.txt')
  do iz = 1, 3
    z = zs(iz); n = 781; r0 = 1d-5; dx = log(2.3d0/r0)/(n - 1)
    do j = 1, n
      rx(j) = r0*exp(dx*(j - 1))
      ! r*V in Hartree: screened nucleus
      vr(j) = -z*exp(-1.1d0*rx(j)) - 0.2d0*rx(j)
    end do
    do irel = 0, 1
      do l = 0, 3
        eh = -0.1d0 + 0.25d0*l
        call outwinb(irel == 1, vr, rx, dx, n, eh, dble(l), val, slo, nodes, z)
        write (14, '(f6.1,i3,i3,es25.16e3,i4,8es25.16e3)') z, irel, l, eh, nodes, val, slo, &
          a(100), b(100), a(781), b(781), ap(400), bp(400)
      end do
    end do
  end do
end program
