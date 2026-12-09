program conf
  implicit none
  character(len=200) :: line
  integer :: i,j,k,l,m,n,p,atype(6050),atm
  integer :: natoms, nbonds, nangles,nimpropers
  real :: a, rx(6050), ry(6050), rz(6050),boxlo,boxhi,box

  open(unit=10,file='data.lmp')
  read(10,'(/)')
  read(10,*)natoms
  read(10,*)
  read(10,*)nbonds
  read(10,*)
  read(10,*)nangles
  read(10,*)
  read(10,*)nimpropers
  read(10,*)
  read(10,*)
  read(10,*)boxlo,boxhi
  box=boxhi-boxlo
  read(10,'(12/)')
  do i=1,6050
    read(10,'(a)')line
    read(line,*)atm
    read(line,*)k,l,atype(atm),a,rx(atm),ry(atm),rz(atm)
  end do
  open(unit=20,file='data.json')
  write(20,'(a)')"{"
  write(20,'(a,f20.6,a)')'"Box length"  :',box,','
  write(20,'(a)')'"Positions"   :   ['
  do atm=1,6049
    write(20,'(i4,",",3(f20.6,","))')atype(atm),rx(atm),ry(atm),rz(atm)
  end do
  write(20,'(i4,",",2(f20.6,","),f20.6,"],")')atype(atm),rx(atm),ry(atm),rz(atm)

  read(10,'(6055/)')
  write(20,'(a)')'"Bonds"   :   ['
  do i=1,nbonds-1
    read(10,*)j,k,l,m
    write(20,'(i4,2(",",i8),",")')k,l,m
  end do
  read(10,*)j,k,l,m
  write(20,'(i4,2(",",i8),"],")')k,l,m

  read(10,'(2/)')
  write(20,'(a)')'"Angles"   :   ['
  do i=1,nangles-1
    read(10,*)j,k,l,m,n
    write(20,'(i4,3(",",i8),",")')k,l,m,n
  end do
  read(10,*)j,k,l,m,n
  write(20,'(i4,3(",",i8),"],")')k,l,m,n

  read(10,'(2/)')
  write(20,'(a)')'"Impropers"   :   ['
  do i=1,nimpropers-1
    read(10,*)j,k,l,m,n,p
    write(20,'(i4,4(",",i8),",")')k,l,m,n,p
    write(6,'(i4,4(",",i8),",")')k,l,m,n,p
  end do
  read(10,*)j,k,l,m,n,p
  write(6,'(i4,4(",",i8),"]")')k,l,m,n,p
  write(20,'(i4,4(",",i8),"]")')k,l,m,n,p
  write(20,'(a)')"}"
  close(unit=20)
  close(unit=10)
end program conf
