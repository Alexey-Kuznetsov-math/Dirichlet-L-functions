program main
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
!    use L_chi_7_3_and_chi_7_5_module, only: L_qp => L_7_5, L_prime_qp => L_7_5_prime
    use L_chi_8_5_module, only: L_qp => L_8_5, L_prime_qp => L_8_5_prime
    use Dirichlet_L_dq_test_module, only: Dirichlet_L, init_character
    use dqmodule
    implicit none

    integer, parameter :: m=8, n=5
    integer, parameter :: qp=selected_real_kind(33,4931)
    complex(qp), parameter :: ii=(0.0_qp,1.0_qp)
    real(qp), parameter :: h=0.001_qp
    character(*), parameter :: names(4)=[character(10) :: 'L(s)','pair(1)','pair(2)','gap']
    integer :: N_tests, nseed, j, ios, total
    integer, allocatable :: seed(:)
    character(64) :: arg
    type(dq_complex) :: chi(m)
    real(qp) :: biggest(4)
    complex(qp) :: worst(4)

    N_tests=1000

    chi=init_character(m,n)
    call random_seed(size=nseed)
    allocate(seed(nseed))
    seed=[(1234567+37*j,j=1,nseed)]
    call random_seed(put=seed)

    total=0
    biggest=-1
    write(*,'(a,i0,a,i0)') 'Conrey label ',m,'.',n
    write(*,'(a)') 'Errors are divided by max(1,abs(reference)).  Pair = L_prime_qp(s).'
    write(*,'(a)') 'Gap compares L_qp(s) with pair(1).  Pair(2) is the derivative.'
    write(*,'(/,a44,a8,4a14)') 'Region  [sigma] x [t]', 'Points', (trim(names(j)),j=1,4)

! Rectangles are specified by the southwest and northeast vertices.
    call rectangle(-15-h-h*ii,5+h+h*ii,N_tests)
    call rectangle(-5-20*ii,20+20*ii,2*N_tests)
    call rectangle(-20-100*ii,20+100*ii,2*N_tests)
    call rectangle(-5+390*ii,20+410*ii,N_tests)
    call rectangle(-20-410*ii,20-390*ii,N_tests)
    call rectangle(-20-1000*ii,20+1000*ii,N_tests)
    call rectangle(-2-10000*ii,3+10000*ii,N_tests)    
    call rectangle(0.5_qp-1000*ii,0.5_qp+1000*ii,N_tests)
    call rectangle(0.5_qp-10000*ii,0.5_qp+10000*ii,N_tests)
    call rectangle(0.5_qp-100000*ii,0.5_qp+100000*ii,N_tests)

contains



    subroutine rectangle(a1,a2,num)
        complex(qp), intent(in) :: a1,a2
        integer, intent(in) :: num
        complex(qp), allocatable :: points(:)
        character(64) :: label
        real(qp) :: u(2)
        integer :: k

        allocate(points(num))
        do k=1,num
            do
                call random_number(u)
                points(k)=a1+cmplx(u(1)*(a2%re-a1%re),u(2)*(a2%im-a1%im),qp)
                if (m/=1 .or. points(k)/=1.0_qp) exit
            end do
        end do
        write(label,'("[",f0.3,",",f0.3,"] x [",f0.3,",",f0.3,"]")') a1%re,a2%re,a1%im,a2%im
        call check_points(label,points)
    end subroutine rectangle

    subroutine check_points(label,points)
        character(*), intent(in) :: label
        complex(qp), intent(in) :: points(:)
        real(qp), allocatable :: errors(:,:)
        real(qp) :: peak(4)
        integer :: k,l

        allocate(errors(4,size(points)))
!$omp parallel do schedule(dynamic)
        do k=1,size(points)
            call check_one(points(k),errors(:,k))
        end do
!$omp end parallel do
        do l=1,4
            k=maxloc(errors(l,:),dim=1)
            peak(l)=errors(l,k)
            if (peak(l)>biggest(l)) then
                biggest(l)=peak(l)
                worst(l)=points(k)
            end if
        end do
        total=total+size(points)
        write(*,'(a44,i8,4es14.5)') trim(label),size(points),peak
        flush(output_unit)
    end subroutine check_points

    subroutine check_one(s,err)
        complex(qp), intent(in) :: s
        real(qp), intent(out) :: err(4)
        complex(qp) :: f,pair(2)
        type(dq_complex) :: ref(0:1), value, both, deriv
        type(dq_real) :: scale0,scale1

        f=L_qp(s)
        pair=L_prime_qp(s)
        if (.not.all(ieee_is_finite([f%re,f%im,pair%re,pair%im]))) then
            write(error_unit,*) 'Nonfinite quadruple-precision result at ',s
            error stop 1
        end if
! Promote the same binary128 argument. Subtract the values in DQ precision.
        ref=Dirichlet_L(dqcmplx(s),chi)
        value=dqcmplx(f)
        both=dqcmplx(pair(1))
        deriv=dqcmplx(pair(2))
        scale0=max(dqreal(1),abs(ref(0)))
        scale1=max(dqreal(1),abs(ref(1)))
        err(1)=qreal(abs(value-ref(0))/scale0)
        err(2)=qreal(abs(both-ref(0))/scale0)
        err(3)=qreal(abs(deriv-ref(1))/scale1)
        err(4)=qreal(abs(value-both)/scale0)
        if (.not.all(ieee_is_finite(err))) then
            write(error_unit,*) 'Nonfinite comparison at ',s
            error stop 1
        end if
    end subroutine check_one
end program main
