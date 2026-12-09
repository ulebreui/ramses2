!################################################################
!################################################################
! Ambipolar EMF of the CPU unsplit solver, ported from RAMSES_ISM
! (patch ion_collapse, mhd/umuscl.f90):
!   - computejb2  : B and J at the edges, Lorentz force J x B (edges)
!   - computambip : EMF_AD = betaad (J x B) x B at the edges
!   - betaadbricolo: coefficient with the nminitimestep threshold
! Called in godunov_fine after unsplit, on the stencil of one oct.
! Not ported (yet): face energy fluxes (fluxad, AD heating), jcell, Hall, Ohm.
! Only depends on nimhd_ionisation (standalone test possible).
!
! RAMSES_ISM -> RAMSES II correspondence:
!   u(l,i,j,k,1)   -> q(i,j,k,1)   density
!   u(l,i,j,k,6:8) -> bf(i,j,k,1:3) left-face B
!   q(l,i,j,k,6:8) -> q(i,j,k,6:8)  cell-centred B
! The emf convention is the same in both codes (emf = -E dt/dx, cf. cmpcurrent).
!################################################################
!################################################################
module nimhd_ambipolar
  use nimhd_ionisation
  implicit none

contains
  !################################################################
  subroutine cmpambip(q,bf,emfx,emfy,emfz,dx,dt, &
       & iu1,iu2,ju1,ju2,ku1,ku2,if1,if2,jf1,jf2,kf1,kf2,np, &
       & nminitimestep,coefad,n,dEad,iqpsi)
    integer,intent(in)::iu1,iu2,ju1,ju2,ku1,ku2
    integer,intent(in)::if1,if2,jf1,jf2,kf1,kf2,np
    integer,intent(in)::nminitimestep
    integer,intent(in)::iqpsi   ! index of -psi in q (warm start of the charges), 0: none
    real(kind=8),intent(in)::dx,dt,coefad
    type(nimhd_t),intent(in)::n
    real(kind=8),dimension(iu1:iu2,ju1:ju2,ku1:ku2,1:np),intent(in)::q
    real(kind=8),dimension(iu1:iu2+1,ju1:ju2+1,ku1:ku2+1,1:3),intent(in)::bf
    real(kind=8),dimension(if1:if2,jf1:jf2,kf1:kf2),intent(inout)::emfx,emfy,emfz
    ! AD energy source of the updated cells (total energy, code units, already x dt):
    ! dEad = Delta e_mag(AD) + beta |J x B|^2 dt, so that e_int only gains the AD heating
    real(kind=8),dimension(iu1:iu2,ju1:ju2,ku1:ku2),intent(out)::dEad

    ! B and J at the edges (computejb2), 1:3 = vector components
    real(kind=8),dimension(iu1:iu2,ju1:ju2,ku1:ku2,1:3)::bemfx,bemfy,bemfz
    real(kind=8),dimension(iu1:iu2,ju1:ju2,ku1:ku2,1:3)::jemfx,jemfy,jemfz
    real(kind=8),dimension(iu1:iu2,ju1:ju2,ku1:ku2,1:3)::florentzx,florentzy,florentzz
    real(kind=8),dimension(iu1:iu2,ju1:ju2,ku1:ku2,1:3,1:3)::bmagij
    real(kind=8),dimension(iu1:iu2,ju1:ju2,ku1:ku2,1:3)::bmagijbis
    ! AD emf at the edges, 1:3 = x,y,z edges
    real(kind=8),dimension(iu1:iu2,ju1:ju2,ku1:ku2,1:3)::emfambdiff
    ! Charges and temperature of the stencil cells
    real(kind=8),dimension(1:ncharge,iu1:iu2,ju1:ju2,ku1:ku2)::charges
    real(kind=8),dimension(iu1:iu2,ju1:ju2,ku1:ku2)::tcell
    real(kind=8),dimension(1:ncharge)::ch_x,ch_y,ch_z
    real(kind=8)::rhox,rhoy,rhoz,rhofx,rhofy,rhofz,rhocellmin
    real(kind=8)::bsquarex,bsquarey,bsquarez,bsquarexx,bsquareyy,bsquarezz,bsquaremax
    real(kind=8)::beta_cell,psi
    ! Energy source
    real(kind=8),dimension(iu1:iu2,ju1:ju2,ku1:ku2)::betaQ
    real(kind=8),dimension(1:3)::dBc,jc,bc,jxb
    real(kind=8)::dBl,dBr
    integer::i,j,k,m,i1,i2,j1,j2,k1,k2

    bemfx=0d0; bemfy=0d0; bemfz=0d0
    jemfx=0d0; jemfy=0d0; jemfz=0d0
    florentzx=0d0; florentzy=0d0; florentzz=0d0
    bmagij=0d0; bmagijbis=0d0; emfambdiff=0d0
    charges=0d0; tcell=1d0
    ch_x=0d0; ch_y=0d0; ch_z=0d0
    betaQ=0d0; dEad=0d0

    ! Range of the edges computed (as in RAMSES_ISM)
    i1=min(1,iu1+1); i2=max(1,iu2-1)
    j1=min(1,ju1+1); j2=max(1,ju2-1)
    k1=min(1,ku1+1); k2=max(1,ku2-1)

    !-------------------------------------------------------------
    ! Charges and temperature of the cells used (i-1..i2)
    !-------------------------------------------------------------
    if(n%ntestDADM/=1)then
       do k=k1-1,k2
          do j=j1-1,j2
             do i=i1-1,i2
                tcell(i,j,k)=cell_temperature(n,q(i,j,k,1),q(i,j,k,5))
                if(n%ntestDADM==2)then
                   ! Warm start from the psi stored by courant_fine (passive scalar -rho psi),
                   ! not stored back (RAMSES_ISM ctoprim)
                   psi=0.0d0
                   if(iqpsi>0)psi=-q(i,j,k,iqpsi)
                   call cell_charges(n,q(i,j,k,1),tcell(i,j,k),psi,charges(:,i,j,k))
                endif
             end do
          end do
       end do
    endif

    !-------------------------------------------------------------
    ! computejb2: magnetic field at the location of the EMFs
    !-------------------------------------------------------------
    ! EMF x
    do k=k1,ku2
       do j=j1,ju2
          do i=iu1,iu2
             bemfx(i,j,k,1)=0.25d0*(q(i,j,k,6)+q(i,j-1,k,6)+q(i,j,k-1,6)+q(i,j-1,k-1,6))
          end do
       end do
    end do
    do k=k1,ku2
       do j=ju1,ju2
          do i=iu1,iu2
             bemfx(i,j,k,2)=0.5d0*(bf(i,j,k,2)+bf(i,j,k-1,2))
          end do
       end do
    end do
    do k=ku1,ku2
       do j=j1,ju2
          do i=iu1,iu2
             bemfx(i,j,k,3)=0.5d0*(bf(i,j,k,3)+bf(i,j-1,k,3))
          end do
       end do
    end do
    ! EMF y
    do k=k1,ku2
       do j=ju1,ju2
          do i=iu1,iu2
             bemfy(i,j,k,1)=0.5d0*(bf(i,j,k,1)+bf(i,j,k-1,1))
          end do
       end do
    end do
    do k=k1,ku2
       do j=ju1,ju2
          do i=i1,iu2
             bemfy(i,j,k,2)=0.25d0*(q(i,j,k,7)+q(i-1,j,k,7)+q(i,j,k-1,7)+q(i-1,j,k-1,7))
          end do
       end do
    end do
    do k=ku1,ku2
       do j=ju1,ju2
          do i=i1,iu2
             bemfy(i,j,k,3)=0.5d0*(bf(i-1,j,k,3)+bf(i,j,k,3))
          end do
       end do
    end do
    ! EMF z
    do k=ku1,ku2
       do j=j1,ju2
          do i=iu1,iu2
             bemfz(i,j,k,1)=0.5d0*(bf(i,j,k,1)+bf(i,j-1,k,1))
          end do
       end do
    end do
    do k=ku1,ku2
       do j=ju1,ju2
          do i=i1,iu2
             bemfz(i,j,k,2)=0.5d0*(bf(i,j,k,2)+bf(i-1,j,k,2))
          end do
       end do
    end do
    do k=ku1,ku2
       do j=j1,ju2
          do i=i1,iu2
             bemfz(i,j,k,3)=0.25d0*(q(i,j,k,8)+q(i-1,j,k,8)+q(i,j-1,k,8)+q(i-1,j-1,k,8))
          end do
       end do
    end do

    ! bmagij(i,j,k,m,p): Bm where Bp is naturally defined (e.g. (1,2): Bx at i,j-1/2,k)
    do k=ku1,ku2
       do j=ju1,ju2
          do i=iu1,iu2
             do m=1,3
                bmagij(i,j,k,m,m)=bf(i,j,k,m)
             end do
          end do
       end do
    end do
    do k=ku1,ku2            ! Bx,y
       do j=j1,ju2
          do i=iu1,i2
             bmagij(i,j,k,1,2)=0.5d0*(q(i,j,k,6)+q(i,j-1,k,6))
          end do
       end do
    end do
    do k=k1,ku2             ! Bx,z
       do j=ju1,ju2
          do i=iu1,i2
             bmagij(i,j,k,1,3)=0.5d0*(q(i,j,k,6)+q(i,j,k-1,6))
          end do
       end do
    end do
    do k=ku1,ku2            ! By,x
       do j=ju1,j2
          do i=i1,iu2
             bmagij(i,j,k,2,1)=0.5d0*(q(i,j,k,7)+q(i-1,j,k,7))
          end do
       end do
    end do
    do k=k1,ku2             ! By,z
       do j=ju1,j2
          do i=iu1,iu2
             bmagij(i,j,k,2,3)=0.5d0*(q(i,j,k,7)+q(i,j,k-1,7))
          end do
       end do
    end do
    do k=ku1,k2             ! Bz,x
       do j=ju1,ju2
          do i=i1,iu2
             bmagij(i,j,k,3,1)=0.5d0*(q(i,j,k,8)+q(i-1,j,k,8))
          end do
       end do
    end do
    do k=ku1,k2             ! Bz,y
       do j=j1,ju2
          do i=iu1,iu2
             bmagij(i,j,k,3,2)=0.5d0*(q(i,j,k,8)+q(i,j-1,k,8))
          end do
       end do
    end do

    ! bmagijbis(i,j,k,m): Bm at the edges, from the 4 neighbouring faces
    do k=k1,ku2
       do j=j1,ju2
          do i=iu1,iu2
             bmagijbis(i,j,k,1)=0.25d0*(bf(i,j,k,1)+bf(i,j-1,k,1)+bf(i,j,k-1,1)+bf(i,j-1,k-1,1))
          end do
       end do
    end do
    do k=k1,ku2
       do j=ju1,ju2
          do i=i1,iu2
             bmagijbis(i,j,k,2)=0.25d0*(bf(i,j,k,2)+bf(i-1,j,k,2)+bf(i,j,k-1,2)+bf(i-1,j,k-1,2))
          end do
       end do
    end do
    do k=ku1,ku2
       do j=j1,ju2
          do i=i1,iu2
             bmagijbis(i,j,k,3)=0.25d0*(bf(i,j,k,3)+bf(i-1,j,k,3)+bf(i,j-1,k,3)+bf(i-1,j-1,k,3))
          end do
       end do
    end do

    ! Current at the EMFs: jemfx(i,j,k,m) = Jm at i,j-1/2,k-1/2 (dx=dy=dz)
    do k=k1,k2
       do j=j1,j2
          do i=i1,i2
             jemfx(i,j,k,1)=(bf(i,j,k,3)-bf(i,j-1,k,3))/dx-(bf(i,j,k,2)-bf(i,j,k-1,2))/dx
             jemfx(i,j,k,2)=(bmagij(i,j,k,1,2)-bmagij(i,j,k-1,1,2))/dx-(bmagijbis(i+1,j,k,3)-bmagijbis(i,j,k,3))/dx
             jemfx(i,j,k,3)=(bmagijbis(i+1,j,k,2)-bmagijbis(i,j,k,2))/dx-(bmagij(i,j,k,1,3)-bmagij(i,j-1,k,1,3))/dx

             jemfy(i,j,k,1)=(bmagijbis(i,j+1,k,3)-bmagijbis(i,j,k,3))/dx-(bmagij(i,j,k,2,1)-bmagij(i,j,k-1,2,1))/dx
             jemfy(i,j,k,2)=(bf(i,j,k,1)-bf(i,j,k-1,1))/dx-(bf(i,j,k,3)-bf(i-1,j,k,3))/dx
             jemfy(i,j,k,3)=(bmagij(i,j,k,2,3)-bmagij(i-1,j,k,2,3))/dx-(bmagijbis(i,j+1,k,1)-bmagijbis(i,j,k,1))/dx

             jemfz(i,j,k,1)=(bmagij(i,j,k,3,1)-bmagij(i,j-1,k,3,1))/dx-(bmagijbis(i,j,k+1,2)-bmagijbis(i,j,k,2))/dx
             jemfz(i,j,k,2)=(bmagijbis(i,j,k+1,1)-bmagijbis(i,j,k,1))/dx-(bmagij(i,j,k,3,2)-bmagij(i-1,j,k,3,2))/dx
             jemfz(i,j,k,3)=(bf(i,j,k,2)-bf(i-1,j,k,2))/dx-(bf(i,j,k,1)-bf(i,j-1,k,1))/dx

             ! Lorentz force J x B at the EMFs
             call cross(jemfx(i,j,k,:),bemfx(i,j,k,:),florentzx(i,j,k,:))
             call cross(jemfy(i,j,k,:),bemfy(i,j,k,:),florentzy(i,j,k,:))
             call cross(jemfz(i,j,k,:),bemfz(i,j,k,:),florentzz(i,j,k,:))
          end do
       end do
    end do

    !-------------------------------------------------------------
    ! computambip: EMF_AD = betaad (J x B) x B
    !-------------------------------------------------------------
    do k=k1,k2
       do j=j1,j2
          do i=i1,i2
             rhox=0.25d0*(q(i,j,k,1)+q(i,j-1,k,1)+q(i,j,k-1,1)+q(i,j-1,k-1,1))
             rhoy=0.25d0*(q(i,j,k,1)+q(i-1,j,k,1)+q(i,j,k-1,1)+q(i-1,j,k-1,1))
             rhoz=0.25d0*(q(i,j,k,1)+q(i-1,j,k,1)+q(i,j-1,k,1)+q(i-1,j-1,k,1))
             rhofx=0.5d0*(q(i,j,k,1)+q(i-1,j,k,1))
             rhofy=0.5d0*(q(i,j,k,1)+q(i,j-1,k,1))
             rhofz=0.5d0*(q(i,j,k,1)+q(i,j,k-1,1))
             rhocellmin=min(rhox,rhoy,rhoz,rhofx,rhofy,rhofz)

             bsquarex=sum(bemfx(i,j,k,:)**2)
             bsquarey=sum(bemfy(i,j,k,:)**2)
             bsquarez=sum(bemfz(i,j,k,:)**2)
             bsquarexx=bmagij(i,j,k,1,1)**2+bmagij(i,j,k,2,1)**2+bmagij(i,j,k,3,1)**2
             bsquareyy=bmagij(i,j,k,1,2)**2+bmagij(i,j,k,2,2)**2+bmagij(i,j,k,3,2)**2
             bsquarezz=bmagij(i,j,k,1,3)**2+bmagij(i,j,k,2,3)**2+bmagij(i,j,k,3,3)**2
             bsquaremax=max(bsquarex,bsquarey,bsquarez,bsquarexx,bsquareyy,bsquarezz)

             beta_cell=0.0d0
             if(n%ntestDADM/=1)then
                ! Cell-centred betaad (table or self-consistent, identical for the 3 edges)
                beta_cell=betaad_local(n,max(rhocellmin,n%rho_threshold),charges(:,i,j,k),bsquaremax,tcell(i,j,k))
                ! Edge-averaged charges (used only if nminitimestep=1 and not thresholded)
                ch_x=0.25d0*(charges(:,i,j,k)+charges(:,i,j-1,k)+charges(:,i,j,k-1)+charges(:,i,j-1,k-1))
                ch_y=0.25d0*(charges(:,i,j,k)+charges(:,i-1,j,k)+charges(:,i,j,k-1)+charges(:,i-1,j,k-1))
                ch_z=0.25d0*(charges(:,i,j,k)+charges(:,i-1,j,k)+charges(:,i,j-1,k)+charges(:,i-1,j-1,k))
             endif

             ! Cell coefficient for the AD heating (same beta as the EMF, with the threshold)
             if(n%ntestDADM==1)then
                betaQ(i,j,k)=1.d0/(n%gammaAD*n%rhoi0*q(i,j,k,1))
             else
                betaQ(i,j,k)=beta_cell
                if(nminitimestep==1.and.dt/=0.d0.and.beta_cell*bsquaremax/=0.d0)then
                   if(coefad*dx*dx/(beta_cell*bsquaremax)<=dt)betaQ(i,j,k)=coefad*dx*dx/(dt*bsquaremax)
                endif
             endif

             ! EMF x
             emfambdiff(i,j,k,1)=florentzx(i,j,k,2)*bemfx(i,j,k,3)-florentzx(i,j,k,3)*bemfx(i,j,k,2)
             emfambdiff(i,j,k,1)=emfambdiff(i,j,k,1)* &
                  & betaad_edge(n,rhox,dt,bsquaremax,dx,tcell(i,j,k),ch_x,beta_cell,nminitimestep,coefad)
             ! EMF y
             emfambdiff(i,j,k,2)=florentzy(i,j,k,3)*bemfy(i,j,k,1)-florentzy(i,j,k,1)*bemfy(i,j,k,3)
             emfambdiff(i,j,k,2)=emfambdiff(i,j,k,2)* &
                  & betaad_edge(n,rhoy,dt,bsquaremax,dx,tcell(i,j,k),ch_y,beta_cell,nminitimestep,coefad)
             ! EMF z
             emfambdiff(i,j,k,3)=florentzz(i,j,k,1)*bemfz(i,j,k,2)-florentzz(i,j,k,2)*bemfz(i,j,k,1)
             emfambdiff(i,j,k,3)=emfambdiff(i,j,k,3)* &
                  & betaad_edge(n,rhoz,dt,bsquaremax,dx,tcell(i,j,k),ch_z,beta_cell,nminitimestep,coefad)
          end do
       end do
    end do

    !-------------------------------------------------------------
    ! AD energy source of the updated cells (i,j,k = 1..nn)
    ! Delta B_AD of the 6 faces from the AD emf (same CT as godfine1),
    ! dEad = Bc.dBc + |dBc|^2/2 + betaQ |Jc x Bc|^2 dt
    ! Jc: cell-centred current (RAMSES_ISM jcenter, from bmagij)
    !-------------------------------------------------------------
    do k=min(1,ku1+2),max(1,ku2-2)
       do j=min(1,ju1+2),max(1,ju2-2)
          do i=min(1,iu1+2),max(1,iu2-2)
             ! Bx (left, right faces)
             dBl=(emfambdiff(i  ,j,k,2)-emfambdiff(i  ,j,k+1,2))-(emfambdiff(i  ,j,k,3)-emfambdiff(i  ,j+1,k,3))
             dBr=(emfambdiff(i+1,j,k,2)-emfambdiff(i+1,j,k+1,2))-(emfambdiff(i+1,j,k,3)-emfambdiff(i+1,j+1,k,3))
             dBc(1)=0.5d0*(dBl+dBr)
             ! By
             dBl=(emfambdiff(i,j  ,k,3)-emfambdiff(i+1,j  ,k,3))-(emfambdiff(i,j  ,k,1)-emfambdiff(i,j  ,k+1,1))
             dBr=(emfambdiff(i,j+1,k,3)-emfambdiff(i+1,j+1,k,3))-(emfambdiff(i,j+1,k,1)-emfambdiff(i,j+1,k+1,1))
             dBc(2)=0.5d0*(dBl+dBr)
             ! Bz
             dBl=(emfambdiff(i,j,k  ,1)-emfambdiff(i,j+1,k  ,1))-(emfambdiff(i,j,k  ,2)-emfambdiff(i+1,j,k  ,2))
             dBr=(emfambdiff(i,j,k+1,1)-emfambdiff(i,j+1,k+1,1))-(emfambdiff(i,j,k+1,2)-emfambdiff(i+1,j,k+1,2))
             dBc(3)=0.5d0*(dBl+dBr)
             dBc=dBc*dt/dx
             ! Cell-centred J and B
             jc(1)=(bmagij(i,j+1,k,3,2)-bmagij(i,j,k,3,2))/dx-(bmagij(i,j,k+1,2,3)-bmagij(i,j,k,2,3))/dx
             jc(2)=(bmagij(i,j,k+1,1,3)-bmagij(i,j,k,1,3))/dx-(bmagij(i+1,j,k,3,1)-bmagij(i,j,k,3,1))/dx
             jc(3)=(bmagij(i+1,j,k,2,1)-bmagij(i,j,k,2,1))/dx-(bmagij(i,j+1,k,1,2)-bmagij(i,j,k,1,2))/dx
             bc(1:3)=q(i,j,k,6:8)
             call cross(jc,bc,jxb)
             dEad(i,j,k)=sum(bc*dBc)+0.5d0*sum(dBc**2)+betaQ(i,j,k)*sum(jxb**2)*dt
          end do
       end do
    end do

    !-------------------------------------------------------------
    ! Add to the Godunov EMFs (same ranges as in unsplit)
    !-------------------------------------------------------------
    do k=kf1,kf2
       do j=jf1,jf2
          do i=min(1,iu1+2),max(1,iu2-2)
             emfx(i,j,k)=emfx(i,j,k)+emfambdiff(i,j,k,1)*dt/dx
          end do
       end do
    end do
    do k=kf1,kf2
       do j=min(1,ju1+2),max(1,ju2-2)
          do i=if1,if2
             emfy(i,j,k)=emfy(i,j,k)+emfambdiff(i,j,k,2)*dt/dx
          end do
       end do
    end do
    do k=min(1,ku1+2),max(1,ku2-2)
       do j=jf1,jf2
          do i=if1,if2
             emfz(i,j,k)=emfz(i,j,k)+emfambdiff(i,j,k,3)*dt/dx
          end do
       end do
    end do

  end subroutine cmpambip
  !################################################################
  double precision function betaad_edge(n,rhon,dtlim,bsquare,dx,temper,charges_edge,beta_cell,nminitimestep,coefad)
    ! RAMSES_ISM betaadbricolo (ntestDADM=0, 1 and 2, nambipolar2=0)
    !   ntestDADM=1  : 1/(gammaAD rhoi0 rho_edge)
    !   ntestDADM=0,2: beta_cell; if nminitimestep=1 and dt_AD(cell) <= dtlim,
    !                  beta = coefad dx^2/(dtlim B^2), else betaad at the edge
    !                  (table, or betaad_SC with the edge-averaged charges)
    type(nimhd_t),intent(in)::n
    real(kind=8),intent(in)::rhon,dtlim,bsquare,dx,temper,beta_cell,coefad
    real(kind=8),dimension(1:ncharge)::charges_edge
    integer,intent(in)::nminitimestep
    real(kind=8)::xx,dtt

    if(n%ntestDADM==1)then
       betaad_edge=1.d0/(n%gammaAD*n%rhoi0*rhon)
    else
       betaad_edge=beta_cell
       if(nminitimestep==1.and.dtlim/=0.d0)then
          xx=bsquare*betaad_edge
          if(xx/=0.d0)then
             dtt=coefad*dx*dx/xx
          else
             dtt=1.d39
          endif
          if(dtt<=dtlim)then
             betaad_edge=coefad*dx*dx/(dtlim*bsquare)
          else
             betaad_edge=betaad_local(n,max(rhon,n%rho_threshold),charges_edge,bsquare,temper)
          endif
       endif
    endif
  end function betaad_edge
  !################################################################
  double precision function dt_ambip_cell(n,rho,p,bsquare,dx,coefad,psi)
    ! AD time step of one cell, RAMSES_ISM cmpdt: coefad dx^2/(betaad B^2)
    ! rho, p, bsquare in code units (cell-centred). The coefalfven floor is
    ! applied on the level minimum (newdt_fine), as in RAMSES_ISM courant_fine.
    ! psi (ntestDADM=2): in starting guess, out converged value (warm start)
    type(nimhd_t),intent(in)::n
    real(kind=8),intent(in)::rho,p,bsquare,dx,coefad
    real(kind=8),intent(inout)::psi
    real(kind=8),dimension(1:ncharge)::ch
    real(kind=8)::T,beta,xx

    dt_ambip_cell=1.d36
    if(bsquare<=0.d0)return       ! no field: no AD constraint (avoids eta/0 in betaad_SC)
    if(n%ntestDADM==1)then
       beta=1.d0/(n%gammaAD*n%rhoi0*rho)
    else
       T=cell_temperature(n,rho,p)
       ch=0.0d0
       if(n%ntestDADM==2)call cell_charges(n,rho,T,psi,ch)
       beta=betaad_local(n,max(rho,n%rho_threshold),ch,bsquare,T)
    endif
    xx=bsquare*beta
    if(xx>0.d0)then
       dt_ambip_cell=coefad*dx*dx/xx
    else
       dt_ambip_cell=1.d36
    endif
  end function dt_ambip_cell
  !################################################################
  subroutine cross(a,b,c)
    real(kind=8),dimension(1:3),intent(in)::a,b
    real(kind=8),dimension(1:3),intent(out)::c
    c(1)=a(2)*b(3)-a(3)*b(2)
    c(2)=a(3)*b(1)-a(1)*b(3)
    c(3)=a(1)*b(2)-a(2)*b(1)
  end subroutine cross
end module nimhd_ambipolar