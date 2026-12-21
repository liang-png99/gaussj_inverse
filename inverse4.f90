! inverse4.f90
! 用 Gauss-Jordan 消去法（完全主元）求 4x4 反矩陣，並驗算
! 編譯： gfortran -Wall -o inverse4 inverse4.f90
! 執行： ./inverse4

module gj_mod
  implicit none
  integer, parameter :: dp = kind(1.0d0)
contains

  ! 解 A X = B。返回時 a 被 A 的反矩陣取代，b 被解 X 取代。
  ! ierr = 0 成功；ierr = 1 表示 A 是奇異矩陣，沒有反矩陣。
  subroutine gaussj(a, n, b, m, ierr)
    integer,  intent(in)    :: n, m
    real(dp), intent(inout) :: a(n,n), b(n,m)
    integer,  intent(out)   :: ierr
    integer  :: rowp(n), colp(n)      ! 每一步主元原本的列、行
    logical  :: used(n)               ! 該行是否已當過主元
    integer  :: step, i, j, r, c
    real(dp) :: big, piv, f, tiny_piv

    ierr = 0
    used = .false.
    tiny_piv = n * epsilon(1.0_dp) * maxval(abs(a))

    do step = 1, n
      ! 1. 在還沒用過的列與行中，找絕對值最大的元素當主元
      big = 0.0_dp
      r = 0
      c = 0
      do i = 1, n
        if (used(i)) cycle
        do j = 1, n
          if (used(j)) cycle
          if (abs(a(i,j)) > big) then
            big = abs(a(i,j))
            r = i
            c = j
          end if
        end do
      end do
      if (big <= tiny_piv) then
        ierr = 1
        return
      end if
      used(c) = .true.
      rowp(step) = r
      colp(step) = c
      write(*,'(/,a,i0,a,i0,a,i0,a,f10.6)') &
        '--- 第 ', step, ' 步：主元 a(', r, ',', c, ') =', a(r,c)

      ! 2. 列交換，把主元移到對角線 (c,c)
      if (r /= c) then
        call swap(a(r,:), a(c,:))
        call swap(b(r,:), b(c,:))
        write(*,'(a,i0,a,i0,a)') '交換第 ', r, ' 列與第 ', c, ' 列：'
        call show(a)
      end if

      ! 3. 主元列除以主元；原本變成 1 的位置改存反矩陣的元素
      piv = a(c,c)
      a(c,c) = 1.0_dp
      a(c,:) = a(c,:) / piv
      b(c,:) = b(c,:) / piv

      ! 4. 其他各列減去主元列的倍數，消去第 c 行
      do i = 1, n
        if (i == c) cycle
        f = a(i,c)
        a(i,c) = 0.0_dp
        a(i,:) = a(i,:) - f * a(c,:)
        b(i,:) = b(i,:) - f * b(c,:)
      end do
      write(*,'(a)') '正規化並消去後：'
      call show(a)
    end do

    ! 5. 依相反順序交換行，還原成真正的反矩陣
    write(*,'(/,a)') '--- 還原行的順序'
    do step = n, 1, -1
      if (rowp(step) /= colp(step)) then
        call swap(a(:,rowp(step)), a(:,colp(step)))
        write(*,'(a,i0,a,i0,a)') '交換第 ', rowp(step), &
          ' 行與第 ', colp(step), ' 行'
      end if
    end do
  end subroutine gaussj

  subroutine swap(x, y)
    real(dp), intent(inout) :: x(:), y(:)
    real(dp) :: t(size(x))
    t = x
    x = y
    y = t
  end subroutine swap

  subroutine show(a)
    real(dp), intent(in) :: a(:,:)
    integer :: i
    do i = 1, size(a,1)
      write(*,'(*(f12.6))') a(i,:)
    end do
  end subroutine show

end module gj_mod

program inverse4
  use gj_mod
  implicit none
  integer, parameter :: n = 4
  real(dp) :: a(n,n), ainv(n,n), b(n,1), x(n,1), eye(n,n)
  integer  :: i, ierr

  ! 要換矩陣，改這裡即可（一行程式碼就是矩陣的一列）
  a(1,:) = [2.0_dp, 1.0_dp, 1.0_dp, 0.0_dp]
  a(2,:) = [4.0_dp, 3.0_dp, 3.0_dp, 1.0_dp]
  a(3,:) = [8.0_dp, 7.0_dp, 9.0_dp, 5.0_dp]
  a(4,:) = [6.0_dp, 7.0_dp, 9.0_dp, 8.0_dp]
  b(:,1) = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp]

  eye = 0.0_dp
  do i = 1, n
    eye(i,i) = 1.0_dp
  end do

  write(*,'(a)') '原矩陣 A ='
  call show(a)

  ainv = a          ! gaussj 會覆蓋輸入，所以先複製一份
  x = b
  call gaussj(ainv, n, x, 1, ierr)
  if (ierr /= 0) then
    write(*,'(/,a)') 'A 是奇異矩陣，沒有反矩陣。'
    stop 1
  end if

  write(*,'(/,a)') '反矩陣 A^-1 ='
  call show(ainv)

  write(*,'(/,a)') '驗算一：A * A^-1 ='
  call show(matmul(a, ainv))
  write(*,'(a,es10.2)') '與 I 的最大誤差 =', maxval(abs(matmul(a,ainv) - eye))

  write(*,'(/,a)') '驗算二：A^-1 * A ='
  call show(matmul(ainv, a))
  write(*,'(a,es10.2)') '與 I 的最大誤差 =', maxval(abs(matmul(ainv,a) - eye))

  write(*,'(/,a)') '驗算三：b = (1,2,3,4)，gaussj 解出的 x ='
  call show(transpose(x))
  write(*,'(a,es10.2)') 'A*x 與 b 的最大誤差   =', maxval(abs(matmul(a,x) - b))
  write(*,'(a,es10.2)') 'A^-1*b 與 x 的最大誤差 =', maxval(abs(matmul(ainv,b) - x))
end program inverse4
