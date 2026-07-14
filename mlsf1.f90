module MMod
    use omp_lib
    implicit none
    integer, parameter :: rp = selected_real_kind(8)
    integer, parameter :: n = 128
    real(kind=rp), parameter :: pi = 3.141592653589793d0
    real(kind=rp) :: w,hm0,hmc,b,rx,e1,alpha,eps0,ph,hmin,dx,eta0,u,x0,x1,y0
    real(kind=rp) :: d0,d1,d2,epsh,h0,erp,erl,erpsf,hfp0,psfmax,kvdw,kdl,rq,om
    real(kind=rp) :: em1,em2,poi1,poi2
    integer :: fid,kinit,krough,kiter,flag,flagsf
    data kinit,krough,kiter,hfp0,rq/0,1,2000,7.99d8,3.0d2/
!    data em1,em2,poi1,poi2/3.1d11,4.1d11,0.46d0,0.27d0/
    data em1,em2,poi1,poi2/7d8,3.8d11,0.3d0,0.27d0/
!    data w,e1,eta0,rx,x0,x1,alpha/3.0d0,3.7958d11,0.0008d0,0.0189d0,-1.7d0,1.3d0,0.8d-9/
!    data w,e1,eta0,rx,x0,x1,alpha/800.0d0,2.1978d11,0.096d0,0.01905d0,-1.7d0,1.3d0,18.2d-9/
    data w,e1,eta0,rx,x0,x1,alpha/3.0d0,1.772d9,0.0008d0,0.046d0,-1.7d0,1.3d0,0.8d-9/
contains

subroutine INIT(x,y,r2,g)
    real(kind=rp) :: x(n),y(n),g(n,n),r1(n,n),r2(n,n),c,vres(n,n)
    integer :: i,j

    dx = (x1-x0)/n
    y0 = -0.5d0*(x1-x0)
    do i = 1,n
        x(i) = (x0 + i*dx)
        y(i) = (y0 + i*dx)
    end do
    fid = 15

    if(krough==0)then
        !smooth surface
        r1 = 0
    else if(krough==1)then
        !import 3D rough surface profile from file
        open(fid,file='rq6-128.txt')
!        open(fid,file='surf1_256_3p3nm_new.txt')
        do i = 1,n
            read(fid,*)(r1(i,j), j = 1,n)
        end do
        close(fid)
        fid = fid + 1
        r1 = r1/6.0d0*rq
    else if(krough==2)then
        !sinusoidal surface
        do i = 1,n
            do j = 1,n
                r1(i,j) = 10.0d0*cos(2*pi*x(i)/0.25d0+pi)*cos(2*pi*y(j)/0.25d0)
            end do
        end do
    else if(krough==3)then
        !surface with single asperity
        do i = 1,n
            do j = 1,n
                c = sqrt(x(i)**2 + y(j)**2)
                if(c <= 0.2d0)then
                    r1(i,j) = -1.0d2*(2.0d0**(-6.25d0*(c/0.2d0)**2) - 2.0d0**(-6.25d0))
                else
                    r1(i,j) = 0
                end if
            end do
        end do
    end if

    r2 = 0
!    open(fid,file='surf2_256_0p5nm_rand.txt')
!    do i = 1,n
!        read(fid,*)(r2(i,j), j = 1,n)
!    end do
!    close(fid)
!    fid = fid + 1
!    r2 = r2*0.5d0

 !   open(fid,file='vres.dat')
 !   do i = 1,n
 !       read(fid,*)(vres(i,j), j = 1,n)
 !   end do
 !   close(fid)
 !   fid = fid + 1

    do i = 1,n
        do j = 1,n
            g(i,j) = b/(2.0d0*rx)*(x(i)**2+y(j)**2) + (r1(i,j) + r2(i,j))*1d-9/b + vres(i,j)
        end do
    end do
end subroutine

subroutine INITP(x,y,p,h)
    real(kind=rp) :: x(n),y(n),p(n,n),h(n,n),c,d
    integer :: i,j

    if(kinit==0)then
        !zero pressure initialization
        p = 0
    else if(kinit==1)then
        !Hertz pressure for smooth surface as initial pressure
        do i = 1,n
            d = 1 - x(i)*x(i)
            do j = 1,n
                c = d - y(j)*y(j)
                if(c<=0) p(i,j) = 0
                if(c>0) p(i,j) = sqrt(c)
            end do
        end do
    else if(kinit==2)then
        !import pressure from file
        open(fid,file='p1.dat')
        read(fid,*)(x(i),i=1,n)
        read(fid,*)h0
        do i = 1,n
            read(fid,*)(p(i,j),j=1,n)
        end do
        do i = 1,n
            read(fid,*)(h(i,j),j=1,n)
        end do
        close(fid)
        fid = fid + 1
    end if
end subroutine

subroutine UPDATE(h,aak,ro,eps,eta,p,v,g,psf,psfc,kneg,ksf)
    !update information based on current pressure
    real(kind=rp) :: h(n,n),ro(n,n),eps(n,n),eta(n,n),p(n,n),v(n,n),g(n,n),psf(n,n),psfc(n,n)
    complex(kind=rp) :: aak(n*2,n*2)
    integer :: i,j,kneg(n,n),ksf(n,n)
    real(kind=rp) :: a1,a2,bk,bld,psf0

    call VI(p+psf,v,aak)

    hmin = 1.0d3
    a1 = 0.6d-9*ph
    a2 = 1.7d-9*ph
    do i = 1,n
        do j = 1,n
            h(i,j) = g(i,j) + v(i,j) + h0
            if(h(i,j)<hmin) hmin = h(i,j)
            if(h(i,j)<0)then
                ro(i,j)  = 1 + a1*p(i,j)/(1+a2*p(i,j))
                eta(i,j) = exp(alpha*ph*p(i,j))
                eps(i,j) = 0
            else if(h(i,j)<=epsh .and. kneg(i,j)>=kiter)then
                ro(i,j) = 1
                eta(i,j) = 1
                eps(i,j) = 0
            else
                ro(i,j)  = 1 + a1*p(i,j)/(1+a2*p(i,j))
                eta(i,j) = exp(alpha*ph*p(i,j))
                eps(i,j) = eps0*ro(i,j)*h(i,j)**3/eta(i,j)
            end if
        end do
    end do

    flagsf = 1
    bk = b/0.77d-9
    bld = b/0.2d-9
    do i = 1,n
        do j = 1,n
            if(h(i,j)<=0.27d-9/b .and. ksf(i,j)<kiter)then
                flagsf = 0
                psf0 = psfmax
                psfc(i,j) = 0
                ksf(i,j) = ksf(i,j) + 1
            else if(h(i,j)>0.27d-9/b .and. h(i,j)<2d-9/b)then
                psf0 = kdl*exp(-h(i,j)*bk) - kvdw/((h(i,j)*b)**3.0d0) + hfp0*exp(-(h(i,j)*b-0.27d-9)/0.2d-9)
                psfc(i,j) = max(psf0, 0.0d0)/ph
            else
                psf0 = 0
                psfc(i,j) = 0
            end if
            psf0 = max(psf0, 0.0d0)/ph
            psf(i,j) = psf(i,j) + 0.000003d0*(psf0 - psf(i,j))
        end do
    end do
end subroutine

subroutine ITER(pt,h,ro,eps,kneg)
    real(kind=rp) :: p(n,n),h(n,n),ro(n,n),eps(n,n),pt(n,n)
    real(kind=rp) :: phi,p0
    integer :: i,j,i0,i1,j0,j1,kneg(n,n)

    flag = 1
    p = pt
    phi = 30.0d0
    do i = 1,n
        do j = 1,n
            if(h(i,j)<=epsh .and. kneg(i,j)>=kiter)then
                p(i,j)=0
            end if
        end do
    end do

    do j = 2,n-1
        j0 = j - 1
        j1 = j + 1
        do i = 2,n-1
            i0 = i - 1
            i1 = i + 1

            if(h(i,j)>epsh)then
                p0 = (((eps(i,j)+eps(i1,j))*p(i1,j)+(eps(i,j)+eps(i0,j))*p(i0,j) + &
                       (eps(i,j)+eps(i,j1))*p(i,j1)+(eps(i,j)+eps(i,j0))*p(i,j0))/(2.0d0*dx**2) - &
                      (ro(i,j)*(h(i,j)-phi*d0*p(i,j))-ro(i0,j)*(h(i0,j)-phi*d1*p(i,j)))/dx )/ &
                     ((4.0d0*eps(i,j)+eps(i1,j)+eps(i0,j)+eps(i,j1)+eps(i,j0))/(2.0d0*dx**2) + &
                      (ro(i,j)*phi*d0-ro(i0,j)*phi*d1)/dx )
            else
                p0 = (((eps(i,j)+eps(i1,j))*p(i1,j)+(eps(i,j)+eps(i0,j))*p(i0,j) + &
                       (eps(i,j)+eps(i,j1))*p(i,j1)+(eps(i,j)+eps(i,j0))*p(i,j0))/(2.0d0*dx**2) - &
                      (ro(i,j)*(h(i,j)-phi*d0*p(i,j))-ro(i0,j)*(h(i0,j)-phi*d1*p(i,j)))/dx )/ &
                     ((4.0d0*eps(i,j)+eps(i1,j)+eps(i0,j)+eps(i,j1)+eps(i,j0))/(2.0d0*dx**2) + &
                      (ro(i,j)*phi*d0-ro(i0,j)*phi*d1)/dx )
                if(kneg(i,j)<kiter)then
                    kneg(i,j) = kneg(i,j) + 1
                    flag = 0
                else
                    p0 = (0-h(i,j)+phi*d0*(pt(i,j)))/phi/d0
                end if
            end if
            p0 = max(p0, 0.0d0)
            pt(i,j) = pt(i,j)+om*(p0-pt(i,j))
        end do
    end do
end subroutine

subroutine SUBAK(aak)
    !calculate elastic deformation-pressure coefficient matrix
    real(kind=rp) :: xp,xm,yp,ym,a1,a2,a3,a4,x,y,S
    real(kind=rp) :: ak(0:n*2-1,0:n*2-1)
    complex(kind=rp) :: aak(n*2,n*2)
    integer :: i,j

    S(x,y) = x + sqrt(x**2+y**2)
    do i = 0,n-1
        xp = i + 0.5d0
        xm = i - 0.5d0
        do j = 0,i
            yp = j + 0.5d0
            ym = j - 0.5d0
            a1 = S(yp,xp)/S(ym,xp)
            a2 = S(xm,ym)/S(xp,ym)
            a3 = S(ym,xm)/S(yp,xm)
            a4 = S(xp,yp)/S(xm,yp)
            ak(i,j) = xp*log(a1) + ym*log(a2) + xm*log(a3) + yp*log(a4)
            ak(i,j) = ak(i,j)*2.0d0*dx*ph/(pi*e1)
            ak(j,i) = ak(i,j)
        end do
    end do

    do j = 0,n-1
        ak(n,j) = 0
        do i = n+1,2*n-1
            ak(i,j) = ak(2*n-i,j)
        end do
    end do
    do i = 0,2*n-1
        ak(i,n) = 0
        do j = n+1,2*n-1
            ak(i,j) = ak(i,2*n-j)
        end do
    end do
    d0 = ak(0,0)
    d1 = ak(1,0)
    d2 = ak(2,0)

    aak = ak
!$omp parallel do
    do j = 1,2*n
        call FFT(aak(:,j),2*n,-1)
    end do
!$omp parallel do
    do i = 1,2*n
        call FFT(aak(i,:),2*n,-1)
    end do
end subroutine

subroutine VI(p,v,aak)
    !calculate elastic deformation by DC-FFT method
    real(kind=rp) :: v(n,n),p(n,n)
    complex(kind=rp) :: aak(n*2,n*2),t(n*2,n*2),pp(2*n,2*n)
    integer :: i,j

    pp = 0
    pp(1:n,1:n) = p
!$omp parallel do
    do j = 1,n*2
        call FFT(pp(:,j),n*2,-1)
    end do
!$omp parallel do
    do i = 1,n*2
        call FFT(pp(i,:),n*2,-1)
    end do

    t = pp*aak
!$omp parallel do
    do i = 1,n*2
        call FFT(t(i,:),2*n,1)
    end do
    t = t/(2*n)
!$omp parallel do
    do j = 1,n*2
        call FFT(t(:,j),2*n,1)
    end do
    v = real(t(1:n,1:n))/(2*n)
end subroutine

subroutine FFT(x,nn,forback)
    !Subroutine FFT , Cooley-Tukey , radix-2
    complex(kind=rp) :: x(nn)
    complex(kind=rp) :: ctmp
    integer :: forback,ncur,ntmp,itmp,i,j,k,nn
    real(kind=rp) :: e
    ncur = nn
    do
        ntmp = ncur
        e = 2.0d0*pi/ncur
        ncur = ncur/2
        if(ncur<1) exit
        do j = 1,ncur
            do i = j,nn,ntmp
                itmp = i + ncur
                ctmp = x(i) - x(itmp)
                x(i) = x(i) + x(itmp)
                x(itmp) = ctmp*exp(forback*dcmplx(0.0d0, e*(j-1)))
            end do
        end do
    end do
    j = 1
    do i = 1,nn-1
        if (i<j) then
            ctmp = x(j)
            x(j) = x(i)
            x(i) = ctmp
        end if
        k = nn/2
        do while(k<j)
            j = j - k
            k = k/2
        end do
        j = j + k
    end do
end subroutine

subroutine OUTPUT(x,h0,p,psf,h,g,r2,v,fpath)
    real(kind=rp) :: x(n),h0,p(n,n),psf(n,n),h(n,n),g(n,n),r2(n,n),v(n,n),g1(n,n),g2(n,n)
    integer :: i,j
    character(len=8) :: fpath

    open(fid,file=trim(fpath)//'/p1.dat')
!    open(fid,file='p1.dat')
    write(fid,120) (x(i),i=1,n)
    write(fid,120) h0
    do i = 1,n
        write(fid,120) (p(i,j)+psf(i,j),j=1,n)
    end do
    do i = 1,n
        write(fid,120) (h(i,j),j=1,n)
    end do
    do i = 1,n
        write(fid,120) (psf(i,j),j=1,n)
    end do
    close(fid)
    fid = fid + 1

    g1=g+h0-r2*1d-9/b
    g2=0-r2*1d-9/b
    open(fid,file=trim(fpath)//'/g.dat')
!    open(fid,file='g.dat')
    do i = 1,n
        write(fid,120)(g1(i,j),j=1,n)
    end do
    do i = 1,n
        write(fid,120)(g2(i,j),j=1,n)
    end do
    close(fid)
    fid = fid + 1

    open(fid,file=trim(fpath)//'/v.dat')
!    open(fid,file='v.dat')
    do i = 1,n
        write(fid,120)(v(i,j),j=1,n)
    end do
    close(fid)
    fid = fid + 1

120 format(512(es15.7e3,1x))
end subroutine

end module

program MixedLub
    use MMod
    implicit none
    real(kind=rp) :: x(n),y(n),p(n,n),pold(n,n),h(n,n),g(n,n),psf(n,n),psfc(n,n),r2(n,n)
    real(kind=rp) :: ro(n,n),v(n,n),eps(n,n),eta(n,n)
    real(kind=rp) :: g0,u0,w0,hc,ha,sumh,nn,t0
    real(kind=rp) :: sump,wc,wsf,sumpsf,erllist(100)
    real(kind=rp) :: time_begin,time_end,ulist(17)
    complex(kind=rp) :: aak(n*2,n*2)
    integer :: i,j,kr,ku,kneg(n,n),ksf(n,n)
    character(len=8) :: fpath
    integer(kind=rp) :: st,system

   ulist = [0.31416d0, 0.5236d0, 0.9425d0, 1.5708d0, 3.1416d0, 5.236d0, 9.425d0, 15.7d0, 31.4d0, 52.36d0, 94.25d0, &
             1000.0d0, 2000.0d0, 3000.0d0, 4000.0d0, 5d3, 7d3]
!    ulist = [100.0d0, 10.0d0, 1.0d0]
!    ulist = [1.2d0, 4.7d0, 23.5d0, 47.1d0, 94.2d0]

    open(7, file='cof.dat')
    write(7,100)

    e1 = 2/((1-poi1**2)/em1+(1-poi2**2)/em2)
    b = (1.5d0*w*rx/e1)**(1.0d0/3.0d0)
    epsh = 0.27d-9/b
!    rx = e1*b**3/1.5d0/w
    ph = 1.5d0*w/(b*b*pi)
    kvdw = sqrt(0.3d0*5.32d0)*1d-20/6.0d0/pi
    kdl = 2.0d0*8.854d-12*78.4d0*(1d0/0.77d-9)**2.0d0*1.65d-3*2.09d-3
    psfmax = kdl*exp(-0.27d0/0.77d0) - kvdw/((0.27d-9)**3.0d0) + hfp0
    call INIT(x,y,r2,g)
    call SUBAK(aak)

    do ku = 1,4
        call cpu_time(time_begin)

        call INITP(x,y,p,h)

        u = ulist(ku)!*10.0d0**(kuc-2)
        write(fpath, '(f8.2)') u
        u = u*1d-3
        st = system('mkdir '//trim(fpath))

        open(4,file=trim(fpath)//'/out.dat')
!        open(8,file=trim(fpath)//'/err.dat')
!        open(4,file='out.dat')
!        open(8,file='err.dat')

        g0 = alpha*e1
        u0 = eta0*u/(2.0d0*e1*rx)
        w0 = w/(e1*rx*rx)
        hm0 = 3.63d0*g0**0.49d0*u0**0.68d0*w0**(-0.073d0)*(1-exp(-0.68d0*1.03d0))*rx/b
        hmc = 2.69d0*g0**0.53d0*u0**0.67d0*w0**(-0.067d0)*(1-0.61d0*exp(-0.73d0*1.03d0))*rx/b
        eps0 = b*ph/(6.0d0*u*eta0)
        write(*,*)'ETA0,U,HMC,B,PH='
        write(4,*)'ETA0,U,HMC,B,PH='
        write(*,*)eta0,u,hmc*b,b,ph
        write(4,*)eta0,u,hmc*b,b,ph

        if(kinit/=2)then
            call VI(p,v,aak)
            hmin = 1.0d3
            do i = 1,n
                do j = 1,n
                    h(i,j) = g(i,j) + v(i,j)
                    if(h(i,j)<hmin) hmin = h(i,j)
                end do
            end do
            h0 = hm0 - hmin
        end if

        psf = 0
        kr = 0
        kneg = 0
        ksf = 0
        erllist = 1d3
        om = 1.0d0
        call UPDATE(h,aak,ro,eps,eta,p,v,g,psf,psfc,kneg,ksf)

        do
            pold = p
            call ITER(p,h,ro,eps,kneg)
            call UPDATE(h,aak,ro,eps,eta,p,v,g,psf,psfc,kneg,ksf)

            erp = 0
            erpsf = 0
            sumpsf = 0
            sump = 0
            do i = 1,n
                do j = 1,n
!                    erp = erp + abs(p(i,j)+psf(i,j)-pold(i,j))
                    erp = erp + abs(p(i,j)-pold(i,j))
                    erpsf = erpsf + abs(psf(i,j)-psfc(i,j))
                    sump = sump + p(i,j)
                    sumpsf = sumpsf + psfc(i,j)
                end do
            end do
            erp = erp/sump
            if(sumpsf>0)then
                erpsf = erpsf/sumpsf
            else
                erpsf = 0
                           psf = psfc
            end if
            sump = 0
            do i = 1,n
                do j = 1,n
                    sump = sump + p(i,j) + psf(i,j)
                end do
            end do
            sump = sump*dx*dx
            erl = (2.0d0*pi/3.0d0-sump)/(2.0d0*pi/3.0d0)

            !record the sign of erl in the last 100 iterations
            if(om>0.001d0)then
                do i = 1,99
                    erllist(i) = erllist(i+1)
                end do
                erllist(100) = sign(1.0d0, erl)
                if(abs(sum(erllist))<70 .and. abs(sum(erllist(91:100)))<7)then
                    om = om*0.8d0
                    erllist = 1d3
                end if
            end if
!            write(*,130)erp,erpsf,hmin,erl,om
!            write(8,130)erp,erpsf,hmin,erl,om

            if(abs(erl)<1d-6 .and. erp<1d-6 .and. erpsf<1d-2 .and. flag==1 .and. flagsf==1)then
                exit
            end if

            !adjust rigid-body displacement
            h0 = h0 - 1d-5*erl

            kr = kr + 1
            if(kr>1000)then
                open(fid,file=trim(fpath)//'/p1.dat')
                write(fid,120)(x(i),i=1,n)
                write(fid,*) h0
                do i = 1,n
                    write(fid,120)(p(i,j)+psf(i,j),j=1,n)
                end do
                do i = 1,n
                    write(fid,120)(h(i,j),j=1,n)
                end do
                do i = 1,n
                    write(fid,120)(psf(i,j),j=1,n)
                end do
                close(fid)
                fid = fid + 1
                kr = 0
            end if
        end do

!        close(8)
        call OUTPUT(x,h0,p,psf,h,g,r2,v,fpath)

        do i = 1,n
            if(x(i)<=0 .and. x(i+1)>0)then
                hc = ( h(i,n/2)+h(i+1,n/2) )/2
                exit
            end if
        end do

        sumh = 0
        nn = 0
        do i = 1,n
            do j = 1,n
                if(x(i)**2+y(j)**2 <= 4.0d0/9.0d0)then
                    nn = nn + 1
                    sumh = sumh + h(i,j)
                end if
            end do
        end do
        ha = sumh/nn

        sumh = 0
        do i = 1,n
            do j = 1,n
                sumh = sumh + psf(i,j)
            end do
        end do
        wsf = sumh*dx*dx/sump
        sumh = 0
        do i = 1,n
            do j = 1,n
                if(h(i,j)<=epsh)then
                    sumh = sumh + p(i,j)
                end if
            end do
        end do
        wc = sumh*dx*dx/sump

        t0 = 0
        do i = 2,n
            do j = 1,n
                if(h(i,j)>epsh)then
                    if(h(i-1,j)>epsh)then
                        t0 = t0 + h(i,j)*b/2*(p(i,j)-p(i-1,j))*ph/(dx*b) + eta(i,j)*eta0/(h(i,j)*b)*u
                    else
                        t0 = t0 + h(i,j)*b/2*p(i,j)*ph/(dx*b) + eta(i,j)*eta0/(h(i,j)*b)*u
                    end if
                else
                    t0 = t0 + p(i,j)*ph*0.2d0
                end if
            end do
        end do
        t0 = t0*dx*dx*b*b

        call cpu_time(time_end)

        write(4,*)'HMIN,HC,HA,H0,WC,WSF'
        write(4,*)hmin*b,hc*b,ha*b,h0*b,wc,wsf
        write(4,*)'COFlow'
        write(4,*)t0/w
        write(4,*)'TIME,om'
        write(4,*)time_end-time_begin,om
        close(4)
        write(7,110) u*1d3, t0/w, ha*b*1d9, wsf*1d2, wc*1d2, (time_end-time_begin)/64.0d0
    end do
    close(7)
100 format('speed',10x,'coflow',9x,'ha',10x,'sf ratio',4x,'contact ratio',3x,'time')
110 format((f8.2),6x,(f10.8),4x,(f9.4),5x,(f6.3),6x,(f6.3),7x,(f6.1))
120 format(512(es15.7e3,1x))
130 format('erp =',(es13.6),2x,'erpsf =',(es13.6),2x,'hmin =',(es13.6),2x,'erl =',(es13.6),2x,(f5.3))
    stop
end program

