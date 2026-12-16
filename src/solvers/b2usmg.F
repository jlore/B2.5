      subroutine b2usmg(nCv,nregionv,geo,mpg,solvereg,bcgrad,aa)
      use b2mod_types
      use b2us_geo, only : geometry
      use b2us_map, only : mapping
      implicit none
      integer, intent(in) :: nCv, nregionv
      type(geometry), intent(in) :: geo
      type(mapping), intent(in) :: mpg
      logical, intent(in) :: solvereg(0:nregionv)
      real(kind=R8), intent(in) :: bcgrad(nCv,0:1)
      real(kind=R8), intent(inout) :: aa(mpg%nCmxNv)

      integer iCv, iFc, iCv2, iVx, iv, j, j0, j1, row0, row1
      real(kind=R8) :: volsum, coeff, weight
      external xertst

*     Complete -dR/du for R=K*(G+ui-a*(v2-v1)-ug), with K and a
*     frozen at the BC evaluation. bcgrad(:,0:1) stores K and K*a.
*     The guard diagonal K is already in the momentum source matrix.
*     Add only -K at the domain cell and K*a*(w2-w1) at vertex cells.
*     Vertex weights and normalization must match intvertex_s.
      do iCv = mpg%nCi+1, nCv
        if (.not.solvereg(mpg%cvReg(iCv))) cycle
        if (all(bcgrad(iCv,:).eq.0.0_R8)) cycle
        call xertst(mpg%cvFcP(iCv,2).eq.1,
     &    'b2usmg: gradient guard cell must have one face')
        iFc = mpg%cvFc(mpg%cvFcP(iCv,1))
        call xertst(any(mpg%fcCv(iFc,:).eq.iCv),
     &    'b2usmg: boundary face does not contain guard cell')
        iCv2 = mpg%fcCv(iFc,1)+mpg%fcCv(iFc,2)-iCv
        call xertst(iCv2.ge.1.and.iCv2.le.mpg%nCi,
     &    'b2usmg: gradient BC has no adjacent domain cell')
        row0 = mpg%cvNvP(iCv,1)
        row1 = row0+mpg%cvNvP(iCv,2)-1
        call add_column(iCv2,-bcgrad(iCv,0))
        if (bcgrad(iCv,1).eq.0.0_R8) cycle
        do iv = 1, 2
          iVx = mpg%fcVx(iFc,iv)
          j0 = mpg%vxCvP(iVx,1)
          j1 = j0+mpg%vxCvP(iVx,2)-1
          volsum = 0.0_R8
          do j = j0, j1
            volsum = volsum+1.0_R8/geo%vxVol(j)
          enddo
          coeff = bcgrad(iCv,1)
          if (iv.eq.1) coeff = -coeff
          do j = j0, j1
            weight = (1.0_R8/geo%vxVol(j))/(volsum+1.0e-30_R8)
            call add_column(mpg%vxCv(j),coeff*weight)
          enddo
        enddo
      enddo

      contains

      subroutine add_column(iCol,value)
      implicit none
      integer, intent(in) :: iCol
      real(kind=R8), intent(in) :: value
      integer k
      logical found

*     Unsolved regions have zero velocity correction. No coefficient
*     from an active row is needed for those frozen columns.
      if (.not.solvereg(mpg%cvReg(iCol))) return
      found = .false.
      do k = row0, row1
        if (mpg%cvNv(k).ne.iCol) cycle
        aa(k) = aa(k)+value
        found = .true.
        exit
      enddo
      call xertst(found,'b2usmg: missing boundary Jacobian column')

      end subroutine add_column
      end subroutine b2usmg
