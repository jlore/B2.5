      subroutine b2usmr(nCv,nVx,geo,mpg,ua,bcgrad,smb)
      use b2mod_types
      use b2us_geo, only : geometry
      use b2us_map, only : mapping
      implicit none
      integer, intent(in) :: nCv, nVx
      type(geometry), intent(in) :: geo
      type(mapping), intent(in) :: mpg
      real(kind=R8), intent(in) :: ua(nCv), bcgrad(nCv,0:3)
      real(kind=R8), intent(inout) :: smb(nCv,0:3)
      real(kind=R8), external :: intvertex_s
      integer iCv, iFc, iCv2
      real(kind=R8) v1, v2, change

*     smb is a fresh local copy of the cached momentum source. Replace
*     its lagged neighbour velocities by current values for
*     R=K*(G+ui-a*(v2-v1)-ug). The source evaluation stores K, K*a,
*     ui_ref and (v2-v1)_ref in bcgrad(:,0:3). K, a and G stay frozen.
*     Leave the cached source and all other source terms unchanged.
      do iCv = mpg%nCi+1, nCv
        if (all(bcgrad(iCv,0:1).eq.0.0_R8)) cycle
        iFc = mpg%cvFc(mpg%cvFcP(iCv,1))
        iCv2 = mpg%fcCv(iFc,1)+mpg%fcCv(iFc,2)-iCv
        change = bcgrad(iCv,0)*(ua(iCv2)-bcgrad(iCv,2))
        if (bcgrad(iCv,1).ne.0.0_R8) then
          v1 = intvertex_s(mpg%fcVx(iFc,1),nCv,nVx,
     &      mpg,geo%vxVol,ua)
          v2 = intvertex_s(mpg%fcVx(iFc,2),nCv,nVx,
     &      mpg,geo%vxVol,ua)
          change = change-bcgrad(iCv,1)*((v2-v1)-bcgrad(iCv,3))
        endif
        smb(iCv,0) = smb(iCv,0)+change
      enddo

      end subroutine b2usmr
