! Driver: call CONTACT's normcg (m_solvpn.f90) from the shipped library on a given grid and
! undeformed distance, and dump the solution.
!
! stdin:
!   line 1: mx my dx dy x0 y0          (x0, y0 = centre of element (1,1))
!   line 2: ga nu ak                   (combined shear modulus, Poisson ratio, Kalker K)
!   line 3: norm pen fn maxcg eps iprec  (norm 0: pen given, 1: fn given; iprec 1: FFT preconditioner)
!   line 4: path of input file with mx*my doubles hs (stream, little endian, row-major in x)
!   line 5: path of output file
! output (stream of doubles): pen, itcg, err, fsum, ps(1:npot), el(1:npot)
program drv_normcg
   use m_hierarch_data
   use m_grids
   use m_gridfunc
   use m_inflcf
   use m_visc
   use m_aijpj
   use m_solvpn
   implicit none
   type(t_ic)       :: ic
   type(t_material) :: mater
   type(t_geomet)   :: geom
   type(t_grid)     :: cgrid
   type(t_eldiv)    :: igs
   type(t_gridfnc3) :: hs, ps
   type(t_inflcf)   :: cs, ms
   integer          :: mx, my, norm, maxcg, iprec, npot, itcg, ii
   real(kind=8)     :: dx, dy, x0, y0, ga, nu, ak, pen, fn, eps, err, fsum
   character(len=512) :: fin, fout

   read(*,*) mx, my, dx, dy, x0, y0
   read(*,*) ga, nu, ak
   read(*,*) norm, pen, fn, maxcg, eps, iprec
   read(*,'(a)') fin
   read(*,'(a)') fout
   npot = mx * my

   call ic_init(ic)
   ic%norm  = norm
   ic%flow  = 0
   call mater_init(mater, ic)
   mater%ga = ga
   mater%nu = nu
   mater%ak = ak

   call grid_create_uniform(cgrid, nxarg=mx, x0arg=x0, dxarg=dx, nyarg=my, y0arg=y0, dyarg=dy)
   call geom_init(geom, cgrid)
   geom%iplan = 1
   call eldiv_new(igs, cgrid, nulify=.true.)
   igs%el(1:npot) = Exter
   call gf3_new(hs, 'drv:hs', cgrid, igs, nulify=.true., lzero=.true.)
   call gf3_new(ps, 'drv:ps', cgrid, igs, nulify=.true., lzero=.true.)

   open(10, file=trim(fin), access='stream', form='unformatted', status='old')
   read(10) (hs%vn(ii), ii = 1, npot)
   close(10)

   call inflcf_new_mxmy(cs, 0, mx, my, dx, dy)
   call elascf_pcwcns(ak, nu, mx, my, dx, dy, 0d0, 0d0, cs)
   cs%ga     = ga
   cs%ga_inv = 1d0 / ga
   if (iprec.eq.1) then
      call inflcf_new_mxmy(ms, 0, mx, my, dx, dy)   ! fft_makeprec fills ms%cf but does not allocate it
      call fft_makeprec(3, cs, 3, ms)
      ms%ga     = ga
      ms%ga_inv = 1d0 / ga
   endif

   call normcg(ic, mater, geom, npot, dx*dy, iprec.eq.1, maxcg, eps, .false., cs, ms, hs, pen, fn,     &
               igs, ps, itcg, err)
   fsum = 0d0
   do ii = 1, npot
      fsum = fsum + ps%vn(ii)
   enddo
   fsum = fsum * dx * dy

   open(11, file=trim(fout), access='stream', form='unformatted', status='replace')
   write(11) pen, dble(itcg), err, fsum
   write(11) (ps%vn(ii), ii = 1, npot)
   write(11) (dble(igs%el(ii)), ii = 1, npot)
   close(11)
   write(*,'(a,i8)') 'ok', itcg
end program drv_normcg
