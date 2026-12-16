      subroutine b2usmi(nCv,nregionv,geo,mpg,solvereg,bcgrad,uold,ua)
      use b2mod_types, only : R8
      use b2us_geo, only : geometry
      use b2us_map, only : mapping
      implicit none
      integer, intent(in) :: nCv, nregionv
      type(geometry), intent(in) :: geo
      type(mapping), intent(in) :: mpg
      logical, intent(in) :: solvereg(0:nregionv)
      real(kind=R8), intent(in) :: bcgrad(nCv,0:1), uold(nCv)
      real(kind=R8), intent(inout) :: ua(nCv)
      integer, parameter :: max_sweeps=200
      real(kind=R8), parameter :: tolerance=1.0e-12_R8
      logical active(nCv), allreg(0:nregionv)
      real(kind=R8), allocatable :: coeff(:,:), aa(:), du(:)
      real(kind=R8) rowmax, value, residual, denom, term, vscale, err
      integer i, j, k, first, last, sweep
      external b2usmg, xertst

*     Extend the accepted pressure-induced increment to gradient guard
*     cells: du_g-du_i+a*(du_v2-du_v1)=0. This preserves the current
*     BC defect, including a nonzero imposed gradient, without changing
*     any domain increment or any guard with another BC. The vertex
*     interpolation couples the unknown guard increments to each other.
      active=.false.
      do i=mpg%nCi+1,nCv
        active(i)=solvereg(mpg%cvReg(i)).and.
     &    any(bcgrad(i,:).ne.0.0_R8)
      enddo
      if (.not.any(active)) return
      call xertst(all(abs(uold).le.huge(1.0_R8)).and.
     &  all(abs(ua).le.huge(1.0_R8)),
     &  'Nonfinite velocity in gradient BC increment')
      if (all(ua.eq.uold)) return
      allocate(coeff(nCv,0:1),aa(mpg%nCmxNv),du(nCv))
      coeff=0.0_R8
      aa=0.0_R8
      du=ua-uold
      call xertst(all(abs(du).le.huge(1.0_R8)),
     &  'Nonfinite gradient BC velocity increment')
      do i=mpg%nCi+1,nCv
        if (.not.active(i)) cycle
        call xertst(bcgrad(i,0).ne.0.0_R8,
     &    'Zero prefactor in gradient BC increment')
        coeff(i,0)=1.0_R8
        coeff(i,1)=bcgrad(i,1)/bcgrad(i,0)
        aa(mpg%cvNvP(i,1))=1.0_R8
        du(i)=0.0_R8
      enddo
*     Reuse the momentum BC matrix with K divided out. All columns
*     participate: increments outside the active guard set are known,
*     not additional unknowns. No global sparse-solver state is used.
      allreg=.true.
      call b2usmg(nCv,nregionv,geo,mpg,allreg,coeff,aa)
      call xertst(all(abs(aa).le.huge(1.0_R8)),
     &  'Nonfinite gradient BC increment matrix')
      do i=mpg%nCi+1,nCv
        if (.not.active(i)) cycle
        first=mpg%cvNvP(i,1)
        last=first+mpg%cvNvP(i,2)-1
        call xertst(mpg%cvNv(first).eq.i,
     &    'Gradient BC increment requires diagonal-first rows')
        rowmax=maxval(abs(aa(first:last)))
        call xertst(rowmax.gt.0.0_R8,
     &    'Empty gradient BC increment row')
        aa(first:last)=aa(first:last)/rowmax
        call xertst(abs(aa(first)).gt.tiny(1.0_R8),
     &    'Zero diagonal in gradient BC increment')
      enddo

*     Gauss-Seidel solves only the coupled guard subsystem. Its actual
*     row residual, not the change between iterates, controls acceptance.
*     Skewed geometries that do not converge abort before ua is changed.
      err=huge(1.0_R8)
      do sweep=1,max_sweeps
        do i=mpg%nCi+1,nCv
          if (.not.active(i)) cycle
          first=mpg%cvNvP(i,1)
          last=first+mpg%cvNvP(i,2)-1
          value=0.0_R8
          do k=first+1,last
            value=value-aa(k)*du(mpg%cvNv(k))
          enddo
          du(i)=value/aa(first)
        enddo
        call xertst(all(abs(du).le.huge(1.0_R8)),
     &    'Nonfinite gradient BC increment solve')
        vscale=maxval(abs(du))
        err=0.0_R8
        if (vscale.eq.0.0_R8) exit
        do i=mpg%nCi+1,nCv
          if (.not.active(i)) cycle
          first=mpg%cvNvP(i,1)
          last=first+mpg%cvNvP(i,2)-1
          residual=0.0_R8
          denom=0.0_R8
          do k=first,last
            j=mpg%cvNv(k)
            term=aa(k)*(du(j)/vscale)
            residual=residual+term
            denom=denom+abs(term)
          enddo
          if (denom.gt.0.0_R8)
     &      err=max(err,abs(residual)/denom)
        enddo
        if (err.le.tolerance) exit
      enddo
      call xertst(err.le.tolerance,
     &  'Gradient BC increment solve did not converge')
      do i=mpg%nCi+1,nCv
        if (active(i)) du(i)=uold(i)+du(i)
      enddo
      call xertst(all(abs(du).le.huge(1.0_R8)),
     &  'Nonfinite velocity after gradient BC increment')
      do i=mpg%nCi+1,nCv
        if (active(i)) ua(i)=du(i)
      enddo
      deallocate(coeff,aa,du)
      end subroutine b2usmi
