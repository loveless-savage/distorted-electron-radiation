clear; close all;
format long
% for all available distortions, see the folder ./LaserFields/
addpath("./LaserFields/")

global Ep w0 z0 tau LaserField;
Ep=sqrt(1e18/2.146e18); % sqrt of intensity
w0=2*pi*3; % beam waist
z0=w0^2/2; % focal length
tau=2*pi*12; % pulse duration in radians

%% sample size & rendering parameters: these will be changed frequently!

% which distortion are we using? For no distortion use @CircularEnvelope
LaserField = @CircularEnvelope;
plottitlestr = join(['Distortion = ',func2str(LaserField)]);

% # of electrons
nmax=100;
% electron trajectory resolution
t_res=2047;
% polar plot resolution
p_res=512;
% frequency band-pass boundaries.  1=fundamental, 2=second harmonic.
fmin=1.3;
fmax=2.2;
% detector latitude for 2D polar plot
latitude=pi/2;
% which plots to show? default is just a 2D polar plot @ the equator
showTrajectories=false;
showFrequencySpectrum=false;
show3dFarField=false;

% array initialization
% time grids -- each electron feels the pulse over a different time interval
t = repmat((-2*pi*50):(4*pi*50/t_res):(2*pi*50),nmax,1);
% trajectory grids -- fill each one with zeros to match the time arrays
[x,y,z,ux,uy,uz,ax,ay,az] = deal(zeros(size(t)));
% polar phi (longitude) coordinates for plotting
p=0:2*pi/(p_res-1):2*pi;
% accumulate photon counts w/ respect to phi
Np=p*0;
Nt=p*0;
% ...and accumulate those counts across all electrons
Np_tot=p*0;
Nt_tot=p*0;
% accumulate frequency spectra for optional analysis
if showFrequencySpectrum
    Ap_bp_tot=Spectrum([0 1]); % when called w/ only one argument, Spectrum()
    At_bp_tot=Spectrum([0 1]); % ...returns an empty array of appropriate size
end
% phi coordinates converted to x+y
pcos=cos(p);
psin=sin(p);
% latitude converted to cylindrical coordinates
s_lat=sin(latitude);
c_lat=cos(latitude);

%% simulate electron trajectories

% grid of initial points
%[xigrid,yigrid] = meshgrid(-0.06*w0:0.04*w0:0.06*w0);
for n_e=1:nmax
    % print electron count progress
    fprintf("Trajectories: %d\n",n_e)

    % random coordinates in the focal plane
    xi=w0;
    yi=w0;
    while xi^2+yi^2>w0^2/2
        xi=w0*2*(rand-0.5);
        yi=w0*2*(rand-0.5);
    end
    zi=z0*2*(rand-0.5);
    % position electron slightly off-center
    % xi=0.25*w0;
    % yi=0;
    % zi=z0*0;
    % read position from array of starting points
    % xi = xigrid(n_e);
    % yi = yigrid(n_e);
    % zi = 0;

    % adjust time inverval so electron will experience the entire pulse envelope
    t(n_e,:) = t(n_e,:) + zi;
    % initial electron momentum + velocity
    pxi=0;
    pyi=0;
    pzi=0;
    %gamma=sqrt(1+pzi^2);
    %uz=pzi/gamma;
    %h=(1-uz)/(1+uz);

    % find the electron trajectory
    [x(n_e,:),y(n_e,:),z(n_e,:),ux(n_e,:),uy(n_e,:),uz(n_e,:),ax(n_e,:),ay(n_e,:),az(n_e,:)] ...
        = Trajectory(t(n_e,:),xi,yi,zi,pxi,pyi,pzi);
end

%% analyze trajectories
cutoff_h = 1700;
[xh,yh,zh] = deal(zeros(200,cutoff_h));
[uxh,uyh,uzh,axh,ayh,azh] = deal(zeros(200,cutoff_h));
for n_e=1:nmax
    % print electron count progress
    fprintf("Avg. Trajectories: %d\n",n_e)
    % apply a higpass filter to isolate oscillations
    fs = t_res/100;
    xhraw = highpass(x(n_e,:)-x(n_e,1),0.7,fs);
    yhraw = highpass(y(n_e,:)-y(n_e,1),0.7,fs);
    zhraw = highpass(z(n_e,:)-z(n_e,1),0.7,fs);
    % trim artifacts on the end
    xh(n_e,:) = xhraw(1:cutoff_h);
    yh(n_e,:) = yhraw(1:cutoff_h);
    zh(n_e,:) = zhraw(1:cutoff_h);
    clear xhraw yhraw zhraw;
    % extrapolate velocity
    uxh(n_e,2:cutoff_h-1)=(xh(n_e,3:cutoff_h)-xh(n_e,1:cutoff_h-2))/(2*4*pi*50/t_res);
    %uxh(n_e,1)=(xh(n_e,2)-xh(n_e,1))/(4*pi*50/t_res);
    %uxh(n_e,cutoff_h)=(xh(n_e,cutoff_h)-xh(n_e,cutoff_h-1))/(4*pi*50/t_res);
    uyh(n_e,2:cutoff_h-1)=(yh(n_e,3:cutoff_h)-yh(n_e,1:cutoff_h-2))/(2*4*pi*50/t_res);
    %uyh(n_e,1)=(yh(n_e,2)-yh(n_e,1))/(4*pi*50/t_res);
    %uyh(n_e,cutoff_h)=(yh(n_e,cutoff_h)-yh(n_e,cutoff_h-1))/(4*pi*50/t_res);
    uzh(n_e,2:cutoff_h-1)=(zh(n_e,3:cutoff_h)-zh(n_e,1:cutoff_h-2))/(2*4*pi*50/t_res);
    %uzh(n_e,1)=(zh(n_e,2)-zh(n_e,1))/(4*pi*50/t_res);
    %uzh(n_e,cutoff_h)=(zh(n_e,cutoff_h)-zh(n_e,cutoff_h-1))/(4*pi*50/t_res);
    % extrapolate acceleration
    axh(n_e,2:cutoff_h-1)=(xh(n_e,3:cutoff_h)-2*xh(n_e,2:cutoff_h-1)+xh(n_e,1:cutoff_h-2))/(4*pi*50/t_res)^2;
    ayh(n_e,2:cutoff_h-1)=(yh(n_e,3:cutoff_h)-2*yh(n_e,2:cutoff_h-1)+yh(n_e,1:cutoff_h-2))/(4*pi*50/t_res)^2;
    azh(n_e,2:cutoff_h-1)=(zh(n_e,3:cutoff_h)-2*zh(n_e,2:cutoff_h-1)+zh(n_e,1:cutoff_h-2))/(4*pi*50/t_res)^2;
end

if showTrajectories % FIXME
    % show average rest frame trajectories
    plot3(xh.',yh.',zh.');
    xlabel('x');ylabel('y');zlabel('z');
    xlim([-0.8 0.8]);ylim([-0.8 0.8]);zlim([-0.8 0.8]);
    hold on;
    % add a vector to show overall direction of electron motion
    trajx = [0 x(2048)-x(1024)];
    trajy = [0,y(2048)-y(1024)];
    trajz = [0,z(2048)-z(1024)];
    trajnorm = sqrt(trajx(2)^2+trajy(2)^2+trajz(2)^2);
    trajx = trajx/trajnorm;
    trajy = trajy/trajnorm;
    trajz = trajz/trajnorm;
    plot3(trajx,trajy,trajz);
    hold off;
    title(join(['pos_i = [',num2str(xi),',',num2str(yi),',',num2str(zi),']']));
    %plot3(xh(n_e,:),yh(n_e,:),zh(n_e,:));xlim([-0.8 0.8]);ylim([-0.3 0.3]);zlim([-0.3 0.3]);
    %title(join(['pos_i = [',num2str(x(n_e,1)),',',num2str(y(n_e,1)),',',num2str(z(n_e,1)),']']));
end % FIXME

%% render each plot in turn
spf = 100;
plot3(x'+repmat(spf*xigrid(:)',t_res+1,1),y'+repmat(spf*yigrid(:)',t_res+1,1),z','Color','#0072BD');
siz = 200;
xlim([-siz siz]);ylim([-siz siz]);zlim([0 25]);
xlabel('x');ylabel('y');zlabel('z');
view([-1 70]);

%% calculate far-field radiation

fig = tiledlayout(1,3);
fig.Parent.Position = [88 338 1360 420];

avgFarField = false;
for n_e=1:nmax
    % print electron count progress
    fprintf("Far-fields: %d\n",n_e)

    % scan around the electron for radiation
    for j=1:p_res % phi (longitude)
        % detector cartesian coordinates in 3D
        xd=s_lat*pcos(j);
        yd=s_lat*psin(j);
        zd=c_lat;
        % find electric field vector + time delay at each detector location
        if avgFarField
            [Ax,Ay,Az,td]=ScatteredField( ...
            t(n_e,1:cutoff_h),xh(n_e,:),yh(n_e,:),zh(n_e,:),uxh(n_e,:),uyh(n_e,:),uzh(n_e,:),axh(n_e,:),ayh(n_e,:),azh(n_e,:), ...
            xd,yd,zd);
        else
        [Ax,Ay,Az,td]=ScatteredField( ...
            t(n_e,:),x(n_e,:),y(n_e,:),z(n_e,:),ux(n_e,:),uy(n_e,:),uz(n_e,:),ax(n_e,:),ay(n_e,:),az(n_e,:), ...
            xd,yd,zd);
        end
        
        % dot products to find longitude (At) + latitude (Ap) polarizations
        At=c_lat*pcos(j)*Ax+c_lat*psin(j)*Ay-s_lat*Az;
        Ap=-psin(j)*Ax+pcos(j)*Ay;
        % break into photon frequencies
        [At_bp,nu]=Spectrum(td,At);
        [Ap_bp,nu]=Spectrum(td,Ap);
        % if we are plotting the frequency spectrum, accumulate from each electron
        if showFrequencySpectrum
            At_bp_tot = At_bp_tot+At_bp;
            Ap_bp_tot = Ap_bp_tot+Ap_bp;
        end
        % band-pass frequencies within range of desired harmonic
        for n_y=1:length(nu)
            if nu(n_y)<fmin||nu(n_y)>fmax
                At_bp(n_y)=0;
                Ap_bp(n_y)=0;
            end
        end
        % inverse fourier transform
        ft=trapz(nu,At_bp)*9.00e-4;
        fp=trapz(nu,Ap_bp)*9.00e-4;
        % find number of photons in frequency band
        Nt(j)=ft/(1.55*(fmax+fmin)/2);
        Np(j)=fp/(1.55*(fmax+fmin)/2);
    end
    % accumulate photon counts
    Nt_tot=Nt_tot+Nt;
    Np_tot=Np_tot+Np;

    % show result for current trajectory
    nexttile(1); cla;
    polarplot(p,Nt,'m',p,Np,'r','LineWidth',2);
    nexttile(2);
    polarplot(p,Nt,'g',p,Np,'b'); hold on;
    nexttile(3);
    polarplot(p,Nt_tot,'g',p,Np_tot,'b','LineWidth',2);
    title(fig,join(['pos_i = [',num2str(x(n_e,1)),',',num2str(y(n_e,1)),',',num2str(z(n_e,1)),']']));
end

if avgFarField
    Nth = Nt_tot;
    Nph = Np_tot;
end

%% polar plot of photon counts as a function of phi
polarplot(p,Nth,'g',p,Nph,'b','LineWidth',2);
title(plottitlestr);
if avgFarField
    hold on;
    polarplot(p,Nth,'g--',p,Nph,'b--');
    legend('\theta full','\phi full','\theta avg','\phi avg','Location','bestoutside');
else
    legend('\theta','\phi','Location','bestoutside');
end

%% frequency plot
if showFrequencySpectrum
    nw = floor(length(nu)/4);
    semilogy(nu(1:nw),At_bp_tot(1:nw),'g',nu(1:nw),Ap_bp_tot(1:nw),'b');
    grid on;
end

%% Plot number of photons on entire sphere.
if show3dFarField
    % latitude resolution
    sph_res=p_res;
    [X,Y,Z]=sphere(sph_res);
    % initialize bins in a 2D array based on spherical coordinates
    Nt_sph=zeros(sph_res+1,sph_res+1);
    Np_sph=Nt_sph;
    % paint across all bins
    for k=1:sph_res+1 % theta (latitude)
        % print electron count progress
        fprintf("Sphere rows: %d\n",k)
        for j=1:sph_res+1 % phi (longitude)
            xd=X(k,j);
            yd=Y(k,j);
            zd=Z(k,j);   
            [Ax,Ay,Az,td]=ScatteredField(t(nmax,:),x,y,z,ux,uy,uz,ax,ay,az,xd,yd,zd);
            c_lat=zd;
            s_lat=sqrt(1-c_lat^2);
            pcos=xd/sqrt(xd^2+yd^2+.0001);
            psin=yd/sqrt(xd^2+yd^2+.0001);
            At=c_lat*pcos*Ax+c_lat*psin*Ay-s_lat*Az;
            Ap=-psin*Ax+pcos*Ay;
            At_bp=At.^2;
            Ap2=Ap.^2;
            [At_bp,nu]=Spectrum(td,At);
            [Ap_bp,nu]=Spectrum(td,Ap);
            % find photons in a certain frequency band
            for n_e=1:length(nu)
                if nu(n_e)<fmin||nu(n_e)>fmax
                    At_bp(n_e)=0;
                    Ap_bp(n_e)=0;
                end
            end
            ft=trapz(nu,At_bp)*9.00e-4;
            fp=trapz(nu,Ap_bp)*9.00e-4;
            Nt_sph(k,j)=ft/(1.55*(fmax+fmin)/2);
            Np_sph(k,j)=fp/(1.55*(fmax+fmin)/2);
        end
    end
    % render bins
    fig3d=figure;
    fig3d.Position = [288 338 960 420];
    % phi polarization
    subplot(1,2,1);
    colormap([0 0 0;0 0 .25;0 0 .5;0 0 .75;0 0 1;0 .25 .75;0 .5 .5;0 .75 .25;0 1 0;.25 .75 0;.5 .5 0;.75 .25 .33;1 0 0;1 .25 .25;1 .5 .5;1 .75 .75;1 1 1]);
    surf(X,Y,Z,Np_sph,'Edgecolor', 'none');
    title('\phi Polarization');
    xlabel('x - axis');
    ylabel('y - axis');
    zlabel('z - axis');
    shading interp;
    axis equal;
    alpha(.5);
    hold on;
    zz= -1:1/10:1;
    [xx,yy,zz] = cylinder(w0*zz./z0);
    zz=(zz-.5)*2;
    c=zz*0;
    surf(xx,yy,zz,c,'Edgecolor','white'); % laser cone
    % theta polarization
    subplot(1,2,2);
    colormap([0 0 0;0 0 .25;0 0 .5;0 0 .75;0 0 1;0 .25 .75;0 .5 .5;0 .75 .25;0 1 0;.25 .75 0;.5 .5 0;.75 .25 .33;1 0 0;1 .25 .25;1 .5 .5;1 .75 .75;1 1 1]);
    surf(X,Y,Z,Nt_sph,'Edgecolor', 'none');
    title('\theta Polarization');
    xlabel('x - axis');
    ylabel('y - axis');
    zlabel('z - axis');
    shading interp;
    axis equal;
    alpha(.5);
    hold on;
    surf(xx,yy,zz,c,'Edgecolor','white'); % laser cone
    hold off;
    sgtitle(plottitlestr); % overall title
end

