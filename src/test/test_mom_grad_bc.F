      program test_mom_grad_bc
      use b2mod_types
      use b2us_geo, only : geometry
      use b2us_map, only : mapping
      use b2mod_mom_scale, only : scale_momentum_system,
     &  momentum_backward_error
      implicit none
      integer, parameter :: nCv=6, nFc=4, nVx=4, nregionv=2
      type(geometry) :: geo
      type(mapping) :: mpg
      real(kind=R8) :: bcgrad(nCv,0:1), bcother(nCv,0:1)
      real(kind=R8) :: aa(nCv*nCv), ab(nCv*nCv), ac(nCv*nCv)
      real(kind=R8) :: base(nCv*nCv), dense(nCv,nCv)
      real(kind=R8) :: u(nCv), du(nCv), rp(nCv), rm(nCv)
      real(kind=R8) :: expected(nCv), action(nCv), h, scale, errmax
      real(kind=R8) :: row_scale(nCv), solve_error
      logical :: solvereg(0:nregionv)
      integer i, j, k
      external b2usmg, xertst

*     Two domain cells and four guard cells. Faces have both possible
*     guard/domain orientations. Shared vertices include guard cells
*     and a domain cell that is not the face neighbour.
      mpg%nCi=2
      mpg%nCv=nCv
      mpg%nFc=nFc
      mpg%nVx=nVx
      mpg%nVmxCv=14
      mpg%nCmxNv=nCv*nCv
      allocate(mpg%cvFcP(nCv,2),mpg%cvFc(nFc))
      allocate(mpg%fcCv(nFc,2),mpg%fcVx(nFc,2))
      allocate(mpg%vxCvP(nVx,2),mpg%vxCv(mpg%nVmxCv))
      allocate(mpg%cvNvP(nCv,2),mpg%cvNv(mpg%nCmxNv))
      allocate(mpg%cvReg(nCv),geo%vxVol(mpg%nVmxCv))
      mpg%cvFcP=0
      do i=1,nFc
        mpg%cvFcP(i+2,:)=(/i,1/)
        mpg%cvFc(i)=i
        mpg%fcVx(i,:)=(/i,mod(i,nVx)+1/)
      enddo
      mpg%fcCv(1,:)=(/1,3/)
      mpg%fcCv(2,:)=(/4,1/)
      mpg%fcCv(3,:)=(/2,5/)
      mpg%fcCv(4,:)=(/6,2/)
      mpg%vxCvP(1,:)=(/1,4/)
      mpg%vxCvP(2,:)=(/5,3/)
      mpg%vxCvP(3,:)=(/8,4/)
      mpg%vxCvP(4,:)=(/12,3/)
      mpg%vxCv=(/1,2,3,6,1,3,4,1,2,4,5,2,5,6/)
      do j=1,mpg%nVmxCv
        geo%vxVol(j)=0.7_R8+0.1_R8*j
        if (mpg%vxCv(j).gt.mpg%nCi) geo%vxVol(j)=0.25e-3_R8
      enddo
*     Dense row storage with the diagonal first, as required by cvNvP.
      do i=1,nCv
        mpg%cvNvP(i,:)=(/(i-1)*nCv+1,nCv/)
        do j=1,nCv
          k=(i-1)*nCv+j
          mpg%cvNv(k)=mod(i+j-2,nCv)+1
          base(k)=0.01_R8*k
        enddo
      enddo
      mpg%cvReg=(/1,2,1,1,2,2/)
      solvereg=.true.
      solvereg(0)=.false.
      bcgrad=0.0_R8

*     Inactive BC coefficients must leave an existing matrix untouched.
      aa=base
      call b2usmg(nCv,nregionv,geo,mpg,solvereg,bcgrad,aa)
      call xertst(all(aa.eq.base),'Zero BC modified matrix')

*     Include skewness of either sign and an orthogonal boundary.
      bcgrad(3,:)=(/2.5_R8,2.5_R8*0.275_R8/)
      bcgrad(4,:)=(/1.5_R8,-1.5_R8*0.3_R8/)
      bcgrad(5,:)=(/3.0_R8,0.0_R8/)
      bcgrad(6,:)=(/4.0_R8,4.0_R8*1.2_R8/)
      u=(/0.4_R8,-2.0_R8,3.0_R8,0.8_R8,-1.2_R8,2.1_R8/)
      call assemble(bcgrad,aa)
      call unpack(aa,dense)
      call xertst(all(dense(1:mpg%nCi,:).eq.0.0_R8),
     &  'Boundary Jacobian modified domain rows')
      h=1.0e-4_R8
      errmax=0.0_R8
      do j=1,nCv
        du=0.0_R8
        du(j)=1.0_R8
        call boundary_residual(u+h*du,bcgrad,rp)
        call boundary_residual(u-h*du,bcgrad,rm)
        expected=-(rp-rm)/(2.0_R8*h)
        action=matmul(dense,du)
        scale=max(1.0_R8,maxval(abs(action)))
        errmax=max(errmax,maxval(abs(action-expected))/scale)
      enddo
      call xertst(errmax.lt.1.0e-9_R8,
     &  'Frozen boundary directional derivative mismatch')

*     A constant velocity increment cannot change a gradient BC.
      du=1.0_R8
      action=matmul(dense,du)
      call xertst(maxval(abs(action)).lt.1.0e-12_R8,
     &  'Gradient Jacobian does not annihilate a constant')

*     Independent source and flux entries must remain in the matrix.
      ab=base
      do i=mpg%nCi+1,nCv
        k=mpg%cvNvP(i,1)
        ab(k)=ab(k)+bcgrad(i,0)
      enddo
      call b2usmg(nCv,nregionv,geo,mpg,solvereg,bcgrad,ab)
      call xertst(maxval(abs(ab-base-aa)).lt.1.0e-12_R8,
     &  'Boundary assembly overwrote existing matrix entries')

*     The summed momentum Jacobian uses a common velocity increment.
      bcother(:,0)=0.7_R8*bcgrad(:,0)
      bcother(:,1)=-0.3_R8*bcgrad(:,1)
      call assemble(bcother,ab)
      call assemble(bcgrad+bcother,ac)
      call xertst(maxval(abs(ac-aa-ab)).lt.1.0e-12_R8,
     &  'Summed momentum boundary Jacobian mismatch')

      call check_source_refresh
      call check_increment_extension

*     Frozen regions have zero increment. Their rows stay unchanged,
*     and active rows must not acquire additional frozen columns.
      solvereg(2)=.false.
      ab=base
      call b2usmg(nCv,nregionv,geo,mpg,solvereg,bcgrad,ab)
      call unpack(ab-base,dense)
      do i=1,nCv
        if (solvereg(mpg%cvReg(i))) cycle
        call xertst(all(dense(i,:).eq.0.0_R8),
     &    'Boundary assembly modified a frozen row')
        call xertst(all(dense(:,i).eq.0.0_R8),
     &    'Boundary assembly modified a frozen column')
      enddo
      call assemble(bcgrad,aa)
      call unpack(aa,dense)
      du=(/0.4_R8,0.0_R8,-0.2_R8,0.7_R8,0.0_R8,0.0_R8/)
      call boundary_residual(u+h*du,bcgrad,rp)
      call boundary_residual(u-h*du,bcgrad,rm)
      expected=-(rp-rm)/(2.0_R8*h)
      action=matmul(dense,du)
      do i=mpg%nCi+1,nCv
        if (.not.solvereg(mpg%cvReg(i))) cycle
        call xertst(abs(action(i)-expected(i)).lt.1.0e-9_R8,
     &    'Masked boundary directional derivative mismatch')
      enddo

*     A manufactured correction with row magnitudes spanning fifty
*     orders must retain its equation and physical input arrays.
      do i=1,nCv
        scale=10.0_R8**(-18+10*(i-1))
        do j=1,nCv
          k=mpg%cvNvP(i,1)+j-1
          aa(k)=-0.125_R8*scale
          if (mpg%cvNv(k).eq.i) aa(k)=2.0_R8*scale
        enddo
      enddo
      call unpack(aa,dense)
      rp=matmul(dense,u)
      ac=aa
      expected=rp
      call scale_momentum_system(nCv,mpg,aa,rp,ab,rm,row_scale)
      call xertst(all(aa.eq.ac).and.all(rp.eq.expected),
     &  'Row scaling modified physical inputs')
      call xertst(all(row_scale.gt.0.0_R8),
     &  'Nonpositive momentum row scale')
      do i=1,nCv
        k=mpg%cvNvP(i,1)
        call xertst(maxval(abs(ab(k:k+nCv-1))).eq.1.0_R8,
     &    'Momentum row not normalized')
      enddo
      solve_error=momentum_backward_error(nCv,mpg,ab,rm,u)
      call xertst(solve_error.lt.1.0e-14_R8,
     &  'Exact correction failed backward error check')
      du=u
      du(3)=du(3)+0.1_R8
      call xertst(momentum_backward_error(nCv,mpg,ab,rm,du)
     &  .gt.1.0e-3_R8,'Inaccurate correction passed error check')
      du=0.0_R8
      rm=0.0_R8
      call xertst(momentum_backward_error(nCv,mpg,ab,rm,du)
     &  .eq.0.0_R8,'Zero correction failed backward error check')
*     The diagnostic itself must not overflow on a large bad solution.
      du=0.5_R8*huge(1.0_R8)
      call xertst(momentum_backward_error(nCv,mpg,ab,rm,du)
     &  .gt.0.1_R8,'Large correction passed error check')

      deallocate(mpg%cvFcP,mpg%cvFc,mpg%fcCv,mpg%fcVx)
      deallocate(mpg%vxCvP,mpg%vxCv,mpg%cvNvP,mpg%cvNv)
      deallocate(mpg%cvReg,geo%vxVol)
      write(*,'(a,es12.4)')
     &  'PASS momentum gradient BC, relative FD error: ',errmax
      write(*,'(a,es12.4)')
     &  'PASS momentum row scaling, backward error: ',solve_error

      contains

      subroutine check_increment_extension
      implicit none
      real(kind=R8) coeff(nCv,0:1), before(nCv), after(nCv)
      real(kind=R8) proposed(nCv), r0(nCv), r1(nCv)
      logical flags(0:nregionv), selected(nCv)
      integer ic, pass

*     Check the BC with intvertex_s, independently of the linear solve.
*     The initial state need not satisfy the nonzero imposed gradient.
      coeff=bcgrad
      flags=solvereg
      before=u
      do pass=1,2
        after=before
        after(1)=after(1)+0.21_R8*pass
        after(2)=after(2)-0.37_R8*pass
        proposed=after
        call boundary_residual(before,coeff,r0)
        call b2usmi(nCv,nregionv,geo,mpg,flags,coeff,before,after)
        call boundary_residual(after,coeff,r1)
        call xertst(maxval(abs(r1-r0)).lt.1.0e-11_R8,
     &    'Pressure increment changed the momentum gradient BC')
        call xertst(all(after(1:mpg%nCi).eq.
     &    proposed(1:mpg%nCi)),
     &    'BC increment extension changed domain velocities')
        call xertst(abs((after(5)-before(5))-
     &    (after(2)-before(2))).lt.1.0e-12_R8,
     &    'Orthogonal BC increment is not the domain increment')
        before=after
      enddo

*     The penalty K cancels, including for the large physical BC rows.
      before=u
      proposed=u+(/0.21_R8,-0.37_R8,0.0_R8,0.0_R8,0.0_R8,0.0_R8/)
      after=proposed
      call b2usmi(nCv,nregionv,geo,mpg,flags,coeff,before,after)
      coeff=1.0e50_R8*coeff
      call b2usmi(nCv,nregionv,geo,mpg,flags,coeff,before,proposed)
      call xertst(maxval(abs(after-proposed)).lt.1.0e-12_R8,
     &  'BC increment depends on the penalty magnitude')

*     Guards on other BC branches and unsolved regions remain fixed,
*     but their known increments still enter shared vertex values.
      coeff=bcgrad
      coeff(4,:)=0.0_R8
      flags(2)=.false.
      selected=.false.
      do ic=mpg%nCi+1,nCv
        selected(ic)=flags(mpg%cvReg(ic)).and.
     &    any(coeff(ic,:).ne.0.0_R8)
      enddo
      before=u
      after=u+(/0.21_R8,0.0_R8,0.0_R8,0.07_R8,0.0_R8,0.0_R8/)
      proposed=after
      call boundary_residual(before,coeff,r0)
      call b2usmi(nCv,nregionv,geo,mpg,flags,coeff,before,after)
      call boundary_residual(after,coeff,r1)
      do ic=1,nCv
        if (selected(ic)) then
          call xertst(abs(r1(ic)-r0(ic)).lt.1.0e-11_R8,
     &      'Masked BC increment has a nonzero gradient')
        else
          call xertst(after(ic).eq.proposed(ic),
     &      'BC extension changed a fixed velocity')
        endif
      enddo
      coeff=0.0_R8
      after=proposed
      call b2usmi(nCv,nregionv,geo,mpg,flags,coeff,before,after)
      call xertst(all(after.eq.proposed),
     &  'Inactive BC increment modified velocities')
      coeff=bcgrad
      after=before
      call b2usmi(nCv,nregionv,geo,mpg,flags,coeff,before,after)
      call xertst(all(after.eq.before),
     &  'Zero pressure increment modified velocities')
      write(*,'(a)') 'PASS momentum gradient BC increment extension'
      end subroutine check_increment_extension

      subroutine check_source_refresh
      implicit none
      real(kind=R8) :: metadata(nCv,0:3), cached(nCv,0:3)
      real(kind=R8) :: refreshed(nCv,0:3), repeated(nCv,0:3)
      real(kind=R8) :: current(nCv), exact(nCv), plus(nCv)
      real(kind=R8) :: minus(nCv), vertex1, vertex2
      real(kind=R8), external :: intvertex_s
      integer ic, jc, face

*     The reference source includes a nonzero imposed gradient and an
*     unrelated source. Several evaluations share the same cache.
      metadata=0.0_R8
      metadata(:,0:1)=bcgrad
      do ic=mpg%nCi+1,nCv
        face=mpg%cvFc(mpg%cvFcP(ic,1))
        jc=mpg%fcCv(face,1)+mpg%fcCv(face,2)-ic
        vertex1=intvertex_s(mpg%fcVx(face,1),nCv,nVx,
     &    mpg,geo%vxVol,u)
        vertex2=intvertex_s(mpg%fcVx(face,2),nCv,nVx,
     &    mpg,geo%vxVol,u)
        metadata(ic,2)=u(jc)
        metadata(ic,3)=vertex2-vertex1
      enddo
      call boundary_residual(u,bcgrad,exact)
      cached(:,0)=exact+bcgrad(:,0)*u+0.23_R8
      cached(:,1)=-bcgrad(:,0)
      cached(:,2:3)=0.03_R8
      refreshed=cached
      call b2usmr(nCv,nVx,geo,mpg,u,metadata,refreshed)
      call xertst(all(refreshed.eq.cached),
     &  'Reference velocity changed the cached source')
      current=u+(/1.1_R8,-0.7_R8,0.4_R8,2.3_R8,-1.8_R8,0.9_R8/)
      refreshed=cached
      call b2usmr(nCv,nVx,geo,mpg,current,metadata,refreshed)
      call boundary_residual(current,bcgrad,exact)
      exact=exact+bcgrad(:,0)*current+0.23_R8
      call xertst(maxval(abs(refreshed(:,0)-exact)).lt.1.0e-12_R8,
     &  'Refreshed boundary source differs from current BC')
      call xertst(all(refreshed(:,1:3).eq.cached(:,1:3)).and.
     &  all(refreshed(1:mpg%nCi,:).eq.cached(1:mpg%nCi,:)),
     &  'BC refresh modified other coefficients or domain sources')
      repeated=cached
      call b2usmr(nCv,nVx,geo,mpg,current,metadata,repeated)
      call xertst(all(repeated.eq.refreshed),
     &  'Repeated BC evaluation accumulated a source correction')

*     Finite differences of the refreshed source must match the same
*     matrix used by the solver, even far from the reference velocity.
      call assemble(bcgrad,aa)
      call unpack(aa,dense)
      do jc=1,nCv
        du=0.0_R8
        du(jc)=h
        refreshed=cached
        call b2usmr(nCv,nVx,geo,mpg,current+du,metadata,refreshed)
        plus=refreshed(:,0)+refreshed(:,1)*(current+du)
        refreshed=cached
        call b2usmr(nCv,nVx,geo,mpg,current-du,metadata,refreshed)
        minus=refreshed(:,0)+refreshed(:,1)*(current-du)
        call xertst(maxval(abs(dense(:,jc)+(plus-minus)/
     &    (2.0_R8*h))).lt.1.0e-9_R8,
     &    'Refreshed residual and boundary matrix are inconsistent')
      enddo
      metadata(:,0:1)=0.0_R8
      refreshed=cached
      call b2usmr(nCv,nVx,geo,mpg,current,metadata,refreshed)
      call xertst(all(refreshed.eq.cached),
     &  'Inactive gradient BC modified source')
      write(*,'(a)') 'PASS momentum gradient BC source refresh'
      end subroutine check_source_refresh

      subroutine assemble(coeff,matrix)
      implicit none
      real(kind=R8), intent(in) :: coeff(nCv,0:1)
      real(kind=R8), intent(out) :: matrix(nCv*nCv)
      integer ic

*     Supply the guard diagonal already present in the source matrix.
      matrix=0.0_R8
      do ic=mpg%nCi+1,nCv
        if (.not.solvereg(mpg%cvReg(ic))) cycle
        matrix(mpg%cvNvP(ic,1))=coeff(ic,0)
      enddo
      call b2usmg(nCv,nregionv,geo,mpg,solvereg,coeff,matrix)
      end subroutine assemble

      subroutine unpack(matrix,result)
      implicit none
      real(kind=R8), intent(in) :: matrix(nCv*nCv)
      real(kind=R8), intent(out) :: result(nCv,nCv)
      integer ic, jc, pos

      result=0.0_R8
      do ic=1,nCv
        do jc=1,mpg%cvNvP(ic,2)
          pos=mpg%cvNvP(ic,1)+jc-1
          result(ic,mpg%cvNv(pos))=matrix(pos)
        enddo
      enddo
      end subroutine unpack

      subroutine boundary_residual(velocity,coeff,residual)
      implicit none
      real(kind=R8), intent(in) :: velocity(nCv), coeff(nCv,0:1)
      real(kind=R8), intent(out) :: residual(nCv)
      real(kind=R8) :: v1, v2
      real(kind=R8), external :: intvertex_s
      integer ic, jc, face

*     Evaluate the BC using the production vertex interpolation, not
*     the assembled matrix. The imposed gradient offset is nonzero.
      residual=0.0_R8
      do ic=mpg%nCi+1,nCv
        face=mpg%cvFc(mpg%cvFcP(ic,1))
        jc=mpg%fcCv(face,1)+mpg%fcCv(face,2)-ic
        v1=intvertex_s(mpg%fcVx(face,1),nCv,nVx,
     &    mpg,geo%vxVol,velocity)
        v2=intvertex_s(mpg%fcVx(face,2),nCv,nVx,
     &    mpg,geo%vxVol,velocity)
        residual(ic)=coeff(ic,0)*(0.17_R8+velocity(jc)-velocity(ic))
     &    -coeff(ic,1)*(v2-v1)
      enddo
      end subroutine boundary_residual
      end program test_mom_grad_bc
