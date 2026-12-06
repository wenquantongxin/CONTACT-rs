! Driver: call CONTACT's elascf_pcwcns from the shipped library and dump cs%cf.
! Input (stdin): akv nuv mx my dx dy xshft yshft ; output: stream file cf.bin (little endian,
! column-major cf(-mx:mx-1,-my:my-1,3,3)) and a one-line header on stdout.
program drv_elascf
   use m_hierarch_data
   use m_inflcf
   use m_visc
   implicit none
   type(t_inflcf) :: cs
   integer        :: mx, my
   real(kind=8)   :: akv, nuv, dx, dy, xs, ys
   character(len=512) :: fname
   read(*,*) akv, nuv, mx, my, dx, dy, xs, ys
   read(*,'(a)') fname
   call inflcf_new_mxmy(cs, 0, mx, my, dx, dy)
   call elascf_pcwcns(akv, nuv, mx, my, dx, dy, xs, ys, cs)
   open(10, file=trim(fname), access='stream', form='unformatted', status='replace')
   write(10) cs%cf(-mx:mx-1, -my:my-1, 1:3, 1:3)
   close(10)
   write(*,'(a,2i6)') 'ok', mx, my
end program drv_elascf
