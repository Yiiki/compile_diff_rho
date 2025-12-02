program diff_rho
implicit none

type rho_data
  integer*4 :: n1,n2,n3,nnodes_tmp
  real*8 :: AL(3,3)
  real*8,allocatable,dimension(:,:,:) :: rho
end type rho_data

type config
  integer*4 :: natom
  real*8 :: AL(3,3)
  integer*4,allocatable :: tatom(:),matom(:,:)
  real*8,allocatable :: xatom(:,:)
end type config

integer*4 :: new_unit,n1,n2,n3,nstruct,istruct,&
             i,j,k
character*256 :: fcfg,frho
type(config) :: ac
type(rho_data),allocatable :: rh(:)
type(rho_data) :: ro, rho1,rho2
integer*4,allocatable :: lw(:,:),up(:,:),filled(:,:,:),lf(:,:),rt(:,:)

integer*4,allocatable,dimension(:) :: idx,idy,idz
integer*4,allocatable,dimension(:) :: isx,isy,isz

character*256 :: file1, file2
logical :: iqst

call getarg(1,file1)
call getarg(2,file2)

inquire(file=trim(file1),exist=iqst)
if(.not.iqst) then
  write(6,*) trim(file1), "not exist, stop"
  stop
end if

inquire(file=trim(file2),exist=iqst)
if(.not.iqst) then
  write(6,*) trim(file2), "not exist, stop"
  stop
end if

call read_rho(file1,rho1)
call read_rho(file2,rho2)

iqst=check_match(rho1,rho2)
if(.not.iqst) then
  write(6,*) "file1 and file2 not match, stop"
  write(6,*) trim(file1), "n1,n2,n3,AL"
  write(6,*) rho1%n1,rho1%n2,rho1%n3
  write(6,*) rho1%AL 
  write(6,*) trim(file2), "n1,n2,n3,AL"
  write(6,*) rho2%n1,rho2%n2,rho2%n3
  write(6,*) rho2%AL 
  stop
end if
ro%n1=rho1%n1
ro%n2=rho1%n2
ro%n3=rho1%n3
ro%nnodes_tmp=1
ro%AL=rho1%AL
allocate(ro%rho(ro%n1,ro%n2,ro%n3))
ro%rho=rho1%rho-rho2%rho
call write_rho("diff_"//trim(file1), ro)

contains

function check_match(rho1,rho2) result(iqst)
implicit none
type(rho_data) :: rho1, rho2
logical :: iqst
iqst=.true.
if(&
rho1%n1.ne.rho2%n1.or.&
rho1%n2.ne.rho2%n2.or.&
rho1%n3.ne.rho2%n3.or.&
al_res(rho1%AL,rho2%AL).gt.1.d-8) iqst=.false.
end function check_match

function al_res(al1,al2) result(res)
implicit none
real*8 :: al1(3,3),al2(3,3),res
real*8 :: a(9),b(9)
a=reshape(al1,[9])
b=reshape(al2,[9])
res=norm2(a-b)
end function al_res

subroutine write_rho(file,p)
implicit none
character(len=*) :: file
type(rho_data) :: p
integer*4 :: n1,n2,n3,nnodes_tmp,nr_n,iread,i,j,k,ii,jj
real*8 :: AL(3,3)
real*8,allocatable :: vr0(:,:,:),vr_tmp(:)
nnodes_tmp=p%nnodes_tmp
n1=p%n1
n2=p%n2
n3=p%n3
AL=p%AL     
allocate(vr0(n1,n2,n3))
vr0=p%rho
open(13,file=trim(adjustl(file)),form="unformatted")
rewind(13)
write(13) n1,n2,n3,nnodes_tmp
write(13) AL
nr_n=(n1*n2*n3)/nnodes_tmp
allocate(vr_tmp(nr_n))
do iread=1,nnodes_tmp
   do ii=1,nr_n
      jj=ii+(iread-1)*nr_n
      i=(jj-1)/(n2*n3)+1
      j=(jj-1-(i-1)*n2*n3)/n3+1
      k=jj-(i-1)*n2*n3-(j-1)*n3
      vr_tmp(ii)=vr0(i,j,k)
   enddo
   if(iread.eq.1) then
   write(6,*) "vr_tmp first 9 "
   write(6,'(3(E16.7E3,1x))') vr_tmp(1:3)
   write(6,'(3(E16.7E3,1x))') vr_tmp(4:6)
   write(6,'(3(E16.7E3,1x))') vr_tmp(7:9)
   endif
   write(13) vr_tmp
enddo
close(13)
deallocate(vr0)
deallocate(vr_tmp)
end subroutine write_rho

subroutine read_rho(file,p)
implicit none
character(len=*) :: file
type(rho_data) :: p
integer*4 :: n1,n2,n3,nnodes_tmp,nr_n,iread,i,j,k,ii,jj
real*8 :: AL(3,3)
real*8,allocatable :: vr0(:,:,:),vr_tmp(:)
open(11,file=trim(adjustl(file)),form="unformatted")
rewind(11)
read(11) n1,n2,n3,nnodes_tmp
read(11) AL
nr_n=(n1*n2*n3)/nnodes_tmp
allocate(vr0(n1,n2,n3))
allocate(vr_tmp(nr_n))
do iread=1,nnodes_tmp
   read(11) vr_tmp
   if(iread.eq.1) then
   write(6,*) "read file1 ..."
   write(6,*) "vr_tmp first 9 "
   write(6,'(3(E16.7E3,1x))') vr_tmp(1:3)
   write(6,'(3(E16.7E3,1x))') vr_tmp(4:6)
   write(6,'(3(E16.7E3,1x))') vr_tmp(7:9)
  endif
  do ii=1,nr_n
      jj=ii+(iread-1)*nr_n
      i=(jj-1)/(n2*n3)+1
      j=(jj-1-(i-1)*n2*n3)/n3+1
      k=jj-(i-1)*n2*n3-(j-1)*n3
      vr0(i,j,k)=vr_tmp(ii)
   enddo
enddo
close(11)
deallocate(vr_tmp)
p%n1=n1
p%n2=n2
p%n3=n3
p%nnodes_tmp=nnodes_tmp
p%AL=AL
allocate(p%rho(n1,n2,n3))
p%rho=vr0
deallocate(vr0)
end subroutine read_rho

subroutine read_config(file,cfg)
implicit none
integer*4 :: new_unit,iatom
character(len=*) :: file
type(config) :: cfg
open(newunit=new_unit,file=trim(file))
rewind(new_unit)
read(new_unit,*) cfg%natom
read(new_unit,*) ! "LATTICE"
read(new_unit,*) cfg%AL(:,1)
read(new_unit,*) cfg%AL(:,2)
read(new_unit,*) cfg%AL(:,3)
read(new_unit,*) ! "POSITION"
allocate(cfg%tatom(cfg%natom))
allocate(cfg%matom(3,cfg%natom))
allocate(cfg%xatom(3,cfg%natom))
do iatom=1,cfg%natom
read(new_unit,*) cfg%tatom(iatom),cfg%xatom(1:3,iatom),cfg%matom(1:3,iatom)
end do
close(new_unit)
end subroutine read_config

end program diff_rho
