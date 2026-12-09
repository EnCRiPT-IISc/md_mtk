module utils
  use, intrinsic :: iso_fortran_env, only: error_unit
  use, intrinsic :: ieee_exceptions, only: ieee_get_flag, ieee_set_flag, ieee_divide_by_zero
  use consts, only: PR, strlen
  use json_module, only: json_core, json_value
  implicit none
  public

contains
  !=============================================================================================================
  subroutine InputFileError(tag,input_file)
    character(len=*), intent(in) :: tag, input_file
    write(error_unit,'(4a)')'Tag : "',trim(tag),'", missing in input file : ',trim(input_file)
    stop
  end subroutine InputFileError

  !=============================================================================================================
  pure function lowercase(string1)  result(string2)
    character(len=*), intent(in)  :: string1
    character(len=:), allocatable :: string2

    integer :: i,length

    length=len(string1)
    allocate(character(len=length) :: string2)
    do i=1,length
      if(lge(string1(i:i),'A') .and. lle(string1(i:i),'Z'))then
        string2(i:i)=achar(iachar(string1(i:i)) + 32 )
      else
        string2(i:i)=string1(i:i)
      end if
    end do
  end function lowercase

  !=============================================================================================================
  pure function uppercase(string1)  result(string2)
    character(len=*), intent(In)  :: string1
    character(len=:), allocatable :: string2

    integer :: i,length

    length=len(string1)
    allocate(character(len=length) :: string2)
    do i=1,length
      if(lge(string1(i:i),'a') .and. lle(string1(i:i),'z'))then
        string2(i:i)=achar(iachar(string1(i:i)) - 32 )
      else
        string2(i:i)=string1(i:i)
      end if
    end do
  end function uppercase

  !============================================================================
  ! Inverts a 3x3 matrix numerically
  !============================================================================
  pure function Invert3x3Matrix(a) result(b)
    real(PR), dimension(3,3), intent(In) :: a
    real(PR), dimension(3,3)             :: b

    real(PR) :: d

    !**Calculate the adjoint matrix
    b(1,1)=a(2,2)*a(3,3)-a(2,3)*a(3,2)
    b(2,1)=a(2,3)*a(3,1)-a(2,1)*a(3,3)
    b(3,1)=a(2,1)*a(3,2)-a(2,2)*a(3,1)
    b(1,2)=a(3,2)*a(1,3)-a(3,3)*a(1,2)
    b(2,2)=a(3,3)*a(1,1)-a(3,1)*a(1,3)
    b(3,2)=a(3,1)*a(1,2)-a(3,2)*a(1,1)
    b(1,3)=a(1,2)*a(2,3)-a(1,3)*a(2,2)
    b(2,3)=a(1,3)*a(2,1)-a(1,1)*a(2,3)
    b(3,3)=a(1,1)*a(2,2)-a(1,2)*a(2,1)

    !** Calculate the determinant
    d=a(1,1)*b(1,1) + a(1,2)*b(2,1) + a(1,3)*b(3,1)

    !** Obtain the inverse
    b=b/d
    
  end function Invert3x3Matrix

  !============================================================================
  ! Multiply 3x3 matrix with vector
  !============================================================================
  pure function Matrix_x_Vector(a,b) result(c)
    real(PR), dimension(3,3), intent(In) :: a
    real(PR), dimension(3), intent(In)   :: b
    real(PR), dimension(3)               :: c

    c(1)=a(1,1)*b(1)+a(1,2)*b(2)+a(1,3)*b(3)
    c(2)=a(2,1)*b(1)+a(2,2)*b(2)+a(2,3)*b(3)
    c(3)=a(3,1)*b(1)+a(3,2)*b(2)+a(3,3)*b(3)

  end function Matrix_x_Vector

  !============================================================================
  ! Multiply vector with 3x3 matrix
  !============================================================================
  pure function Vector_x_Matrix(b,a) result(c)
    real(PR), dimension(3), intent(In)   :: b
    real(PR), dimension(3,3), intent(In) :: a
    real(PR), dimension(3)               :: c

    c(1)=b(1)*a(1,1)+b(2)*a(2,1)+b(3)*a(3,1)
    c(2)=b(1)*a(1,2)+b(2)*a(2,2)+b(3)*a(3,2)
    c(3)=b(1)*a(1,3)+b(2)*a(2,3)+b(3)*a(3,3)

  end function Vector_x_Matrix

  !============================================================================
  ! Multiply 3x3 matrix with 3x3 matrix
  !============================================================================
  pure function Matrix_x_Matrix(a,b) result(c)
    real(PR), dimension(3,3), intent(In) :: a,b
    real(PR), dimension(3,3)             :: c

    c(1,1)=a(1,1)*b(1,1)+a(1,2)*b(2,1)+a(1,3)*b(3,1)
    c(2,1)=a(2,1)*b(1,1)+a(2,2)*b(2,1)+a(2,3)*b(3,1)
    c(3,1)=a(3,1)*b(1,1)+a(3,2)*b(2,1)+a(3,3)*b(3,1)
    c(1,2)=a(1,1)*b(1,2)+a(1,2)*b(2,2)+a(1,3)*b(3,2)
    c(2,2)=a(2,1)*b(1,2)+a(2,2)*b(2,2)+a(2,3)*b(3,2)
    c(3,2)=a(3,1)*b(1,2)+a(3,2)*b(2,2)+a(3,3)*b(3,2)
    c(1,3)=a(1,1)*b(1,3)+a(1,2)*b(2,3)+a(1,3)*b(3,3)
    c(2,3)=a(2,1)*b(1,3)+a(2,2)*b(2,3)+a(2,3)*b(3,3)
    c(3,3)=a(3,1)*b(1,3)+a(3,2)*b(2,3)+a(3,3)*b(3,3)

  end function Matrix_x_Matrix

  !==============================================================================================================
  !**   Rotate Vectors
  !==============================================================================================================
  pure subroutine RotateVectors(Positions,RotationMatrix,RotatePoint)
    real(PR), dimension(:,:), intent(inout) :: Positions
    real(PR), dimension(3,3), intent(IN) :: RotationMatrix
    real(PR), dimension(3), intent(IN) :: RotatePoint

    real(PR), dimension(3) :: vec
    integer :: a,n
    
    n=size(Positions,2)

    !** Rotate atoms of the molecule
    do a=1,n
      vec=Positions(:,a)-RotatePoint
      vec=Matrix_x_Vector(RotationMatrix,vec)
      Positions(:,a)=RotatePoint+vec
    end do

  end subroutine RotateVectors

  !=========================================================================================
  ! Calculates the cross product of two vectors
  !=========================================================================================
  pure function CROSS_PRODUCT(array1,array2) result(array)
    real(Kind=PR), dimension(3), intent(In) :: array1,array2
    real(Kind=PR), dimension(3)             :: array

    array(1)=array1(2)*array2(3)- array1(3)*array2(2)
    array(2)=array1(3)*array2(1)- array1(1)*array2(3)
    array(3)=array1(1)*array2(2)- array1(2)*array2(1)
  end function CROSS_PRODUCT

  !============================================================================
  ! Determines the format specification for diplaying a real number with n 
  ! significant digits (default is 6)
  !============================================================================
  function NumberFormat(a,n) result(fmtstr)
    real(PR), intent(IN) :: a
    integer, intent(in), optional :: n
    character(LEN=strlen)   :: fmtstr

    real(PR) :: b
    integer :: i,m
    logical :: divide_by_zero

    if(present(n))then
      m=n
    else
      m=6
    end if
    b=log10(abs(a))
    call ieee_get_flag(ieee_divide_by_zero,divide_by_zero)
    if(divide_by_zero)then
      call ieee_set_flag(ieee_divide_by_zero,.false.)
      b=-2._PR
    end if
    if(b < real(m,pr) .and. b > -1._PR)then
      i=m-ceiling(b)
      if(i<10)then
        write(fmtstr,'(a,i1,a)')'(f15.',i,')'
      else
        write(fmtstr,'(a,i2,a)')'(f15.',i,')'
      end if
    else
      fmtstr='(es15.5e3)'
    end if
  end function NumberFormat

  elemental function ErrorFunctionComplement(x) result(y)
    implicit none
    real(PR), intent(in) :: x
    real(PR) :: y
    real(PR) :: t, z

    ! Constants for the approximation
    real(PR), parameter :: p = 0.3275911_PR
    real(PR), parameter :: a1 = 0.254829592_PR
    real(PR), parameter :: a2 = -0.284496736_PR
    real(PR), parameter :: a3 = 1.421413741_PR
    real(PR), parameter :: a4 = -1.453152027_PR
    real(PR), parameter :: a5 = 1.061405429_PR

    z = abs(x)

    ! Approximation for erfc using the Abramowitz and Stegun formula
    t = 1.0_PR / (1.0_PR + p*z)

    y=a5
    y=y*t+a4
    y=y*t+a3
    y=y*t+a2
    y=y*t+a1
    y=y*t*exp(-z*z)

    ! Adjust the result based on the sign of x
    if (x < 0.0_PR) then
      y = 2.0_PR - y
    end if
  end function ErrorFunctionComplement
end module utils
