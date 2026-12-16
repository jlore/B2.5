      module b2mod_mom_scale
      use b2mod_types, only : R8
      use b2us_map, only : mapping
      implicit none
      private
      public :: scale_momentum_system, momentum_backward_error
      contains

      subroutine scale_momentum_system(nCv,mpg,aa,rhs,as,rs,scale)
      integer, intent(in) :: nCv
      type(mapping), intent(in) :: mpg
      real(kind=R8), intent(in) :: aa(mpg%nCmxNv), rhs(nCv)
      real(kind=R8), intent(out) :: as(mpg%nCmxNv), rs(nCv)
      real(kind=R8), intent(out) :: scale(nCv)
      integer i, first, last
      external xertst

*     Left scaling preserves the correction equation. The large BC
*     penalty and the physical momentum rows must have comparable
*     magnitudes for numerical pivoting. Retain the physical inputs.
      call xertst(all(abs(aa).le.huge(1.0_R8)).and.
     &  all(abs(rhs).le.huge(1.0_R8)),
     &  'Nonfinite momentum matrix or RHS')
      as=0.0_R8
      do i=1,nCv
        first=mpg%cvNvP(i,1)
        last=first+mpg%cvNvP(i,2)-1
        scale(i)=maxval(abs(aa(first:last)))
        call xertst(scale(i).gt.0.0_R8,
     &    'Empty row in scaled momentum solve')
        as(first:last)=aa(first:last)/scale(i)
        rs(i)=rhs(i)/scale(i)
      enddo
      call xertst(all(abs(rs).le.huge(1.0_R8)),
     &  'Nonfinite scaled momentum RHS')
      end subroutine scale_momentum_system

      function momentum_backward_error(nCv,mpg,aa,rhs,du) result(err)
      integer, intent(in) :: nCv
      type(mapping), intent(in) :: mpg
      real(kind=R8), intent(in) :: aa(mpg%nCmxNv), rhs(nCv), du(nCv)
      real(kind=R8) :: err, vscale, residual, denom, term
      integer i, j, k, first, last

*     Componentwise backward error of the row-normalized system:
*       max_i |(A du - rhs)_i| / (|A| |du| + |rhs|)_i.
*     Scale each row action by the largest participating velocity or
*     RHS magnitude to avoid overflow. An exactly zero row action has
*     zero error; nonfinite data return a failing error value.
      err=huge(1.0_R8)
      if (.not.all(abs(du).le.huge(1.0_R8))) return
      if (.not.all(abs(rhs).le.huge(1.0_R8))) return
      if (.not.all(abs(aa).le.1.0_R8)) return
      err=0.0_R8
      do i=1,nCv
        first=mpg%cvNvP(i,1)
        last=first+mpg%cvNvP(i,2)-1
        vscale=abs(rhs(i))
        do k=first,last
          if (aa(k).eq.0.0_R8) cycle
          j=mpg%cvNv(k)
          vscale=max(vscale,abs(du(j)))
        enddo
        if (vscale.eq.0.0_R8) cycle
        residual=-rhs(i)/vscale
        denom=abs(residual)
        do k=first,last
          if (aa(k).eq.0.0_R8) cycle
          j=mpg%cvNv(k)
          term=aa(k)*(du(j)/vscale)
          residual=residual+term
          denom=denom+abs(term)
        enddo
        if (denom.gt.0.0_R8) err=max(err,abs(residual)/denom)
      enddo
      end function momentum_backward_error
      end module b2mod_mom_scale
