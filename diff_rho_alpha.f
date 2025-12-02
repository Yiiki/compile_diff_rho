      program main
      implicit none
      integer*4 :: n1,n2,n3,nnodes_tmp,nr_n,iread,ii,jj,i,j,k
      real*8 :: AL(3,3)
      real*8,allocatable,dimension(:) :: vr_tmp
      character*100 :: file1,file2
      real*8,allocatable,dimension(:,:,:) :: vr0
      integer*4 :: n1t,n2t,n3t
      real*8 :: ALt(3,3)
      character*100 :: show_flag,cutxc,cutyc,cutzc
      integer*4 :: status
      integer*4 :: cutx,cuty,cutz,Nelec

      call getarg(1,file1)
      call getarg(2,file2)
      call getarg(3,show_flag,status)
      if(status.gt.0) then
              call getarg(4,cutxc)
              call getarg(5,cutyc)
              call getarg(6,cutzc)
              read(cutxc,*) cutx
              read(cutyc,*) cuty
              read(cutzc,*) cutz
      endif
    
      open(11,file=trim("Nelec.input"))
      rewind(11)
      read(11,*) Nelec
      write(6,*) "x - y/N , where N =", Nelec, "is performed"
      close(11)

      open(11,file=trim(adjustl(file1)),form="unformatted")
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
         write(6,'(3(E14.7,1x))') vr_tmp(1:3)
         write(6,'(3(E14.7,1x))') vr_tmp(4:6)
         write(6,'(3(E14.7,1x))') vr_tmp(7:9)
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
!      write(6,*) "n1 n2 n3 ",n1,n2,n3
!      write(6,*) "n1*n2*n3 ",n1*n2*n3
!      write(6,*) "AL(3,3) ",AL
      write(6,*) "nnodes_tmp",nnodes_tmp
      deallocate(vr_tmp)

      open(11,file=trim(adjustl(file2)),form="unformatted")
      rewind(11)
      read(11) n1t,n2t,n3t,nnodes_tmp
      read(11) ALt
      if(sum(abs(ALt-AL)).gt.1d-6) then
              write(6,*) "baaad AL, WARNING"
              write(6,*) "file1 AL",AL
              write(6,*) "file2 AL",ALt
      endif
      if(sum(abs(ALt-AL)).gt.1d-3) then
              write(6,*) "wrong AL, stop"
              write(6,*) "file1 AL",AL
              write(6,*) "file2 AL",ALt
              stop
      endif

      if(n1.ne.n1t .or. n2.ne.n2t .or. n3.ne.n3t) then
              write(6,*) "wrong n123, stop"
              write(6,*) "file1 n123",n1,n2,n3
              write(6,*) "file2 n123",n1t,n2t,n3t
              stop
      endif
      nr_n=(n1*n2*n3)/nnodes_tmp
      allocate(vr_tmp(nr_n))
      do iread=1,nnodes_tmp
         read(11) vr_tmp
         if(iread.eq.1) then
         write(6,*) "read file2 ..."
         write(6,*) "vr_tmp first 9 "
         write(6,'(3(E14.7,1x))') vr_tmp(1:3)
         write(6,'(3(E14.7,1x))') vr_tmp(4:6)
         write(6,'(3(E14.7,1x))') vr_tmp(7:9)
         endif
         do ii=1,nr_n
            jj=ii+(iread-1)*nr_n
            i=(jj-1)/(n2*n3)+1
            j=(jj-1-(i-1)*n2*n3)/n3+1
            k=jj-(i-1)*n2*n3-(j-1)*n3
            vr0(i,j,k)=vr0(i,j,k)-vr_tmp(ii) / (Nelec * 1.d0)
            if(status.gt.0) then
                    if(i.eq.cutx .and. j.eq.cuty .and. k.eq.cutz) then
            write(6,*) "file1          file2           diff"
            write(6,*) "----------     ----------      ----------"
            write(6,'(3(E14.7,1x))') 
     & vr0(i,j,k)+vr_tmp(ii) * (Nelec*1.d0),
     & vr_tmp(ii),
     & vr0(i,j,k)
            write(6,*) i,j,k
                    endif
            endif
         enddo
      enddo
      close(11)
!      write(6,*) "read file2 ..."
!      write(6,*) "vr_tmp first 10 ",vr_tmp(1:10)
!      write(6,*) "n1 n2 n3 ",n1,n2,n3
!      write(6,*) "n1*n2*n3 ",n1*n2*n3
!      write(6,*) "AL(3,3) ",AL
      write(6,*) "nnodes_tmp",nnodes_tmp
      deallocate(vr_tmp)


      nnodes_tmp=1
      open(13,file="diff_"//trim(adjustl(file1)),
     & form="unformatted")
!  the reference vr0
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
         write(6,'(3(E14.7,1x))') vr_tmp(1:3)
         write(6,'(3(E14.7,1x))') vr_tmp(4:6)
         write(6,'(3(E14.7,1x))') vr_tmp(7:9)
         endif
         write(13) vr_tmp
      enddo
      close(13)
!      write(6,*) "writing diff ..."
!      write(6,*) "vr_tmp first 10 ",vr_tmp(1:10)
!      write(6,*) "n1 n2 n3 ",n1,n2,n3
!      write(6,*) "n1*n2*n3 ",n1*n2*n3
!      write(6,*) "AL(3,3) ",AL
      write(6,*) "nnodes_tmp",nnodes_tmp
      deallocate(vr_tmp)

      write(6,*) "n123 and AL info"
      write(6,*) "n1 n2 n3 ",n1,n2,n3
      write(6,*) "n1*n2*n3 ",n1*n2*n3
      write(6,'(A,3(F12.7,1x))') "AL(:,1) ",AL(:,1)
      write(6,'(A,3(F12.7,1x))') "AL(:,2) ",AL(:,2)
      write(6,'(A,3(F12.7,1x))') "AL(:,3) ",AL(:,3)

      stop 
      end
