clc;
clear;
close all;

% !!!ClimateModel is specified in the shell file,don't specify it here
%ClimateModel = 
% !!!Please look at the synthetic data in the following directory and modify your data to the same format, then change the data directory
%load(['/tigress/NLIN/dazhi/NewSyn/UScoast6_AL_',ClimateModel,'_roEst1rmEst1_trk100.mat']);

load('UScoast6_AL_ecearth6_ssp245cal_roEst1rmEst1_trk100');
[NN,NT] = size(vstore100);                        %vstore100= maximum wind speeds (in knots)
                                                  %NN number of storms
                                                  %NT number of timesteps
% !!!specify the output dir
%savedir = ('/scratch/gpfs/ab3838/TCR')
%mkdir(savedir);
% NOTHING SHOULD BE CHANGED AFTER THIS LINE
count=0;

lat100(lat100==0)=NaN;
lon100(isnan(lat100))=NaN;
lon100 = lon100+360;                            %Adjusts longitudes from the range [-180, 180] to [0, 360]

[uta,vta,jmax] = utrans_ping(lat100,lon100);    %uta: u-component of the storm's translational velocity
                                                %vta: v-component of the storm's translational velocity
                                                %jmax= the index of the maximum velocity

%start_storm = 
%end_storm = 

%[q900store,q600store] = qs900b(T600store100,vstore100);  %q900store:specific humidity at 900 hPa
start_storm=2;
end_storm=2;

for n = start_storm:end_storm
%     
     n
%     
    rr = 0:0.1:600;      % range of radial distances (rr) from 0 to 600 km with a step size of 0.1 km
%     
    lat = lat100(n,:);  
    lon = lon100(n,:);
  %  shear = shear100(n,:);
    vmax = vstore100(n,:)*0.514;  %Converts the wind speed from knots to meters per second by multiplying by 0.514.
    rmax = rmw100(n,:);
    t600 = T600store100(n,:);
    ut = uta(n,:);
    vt = vta(n,:);
    ush = 0.514*5*(ut-u850store100(n,:));   %the u-component of the vertical wind shear
    vsh = 0.514*5*(vt-2.5-v850store100(n,:));
    ut = ut*0.514;
    vt = vt*0.514;
    nt = find(isnan(lat),1)-1;
    q = q900store(n,:);
    
    VprofD = zeros(nt,6001);         %VprofD to store the wind profile data
    for jplot = 2:nt-2
        [RR,VV] = WindProf_Dan_rmax(vmax(jplot),rmax(jplot),lat(jplot));
        vtemp = interp1(RR/1000,VV,rr);
        VprofD(jplot,:) = vtemp;
    end
    
    sim_len = nt;
    [rain,~,PLAT_SAVE,PLONG_SAVE,rfull_SAVE,sx,sy,sizej] = TCRM1(lat,lon,ut,vt,ush,vsh,q,rr,VprofD,4000,1,30,nt);
    %[rain,Rainfri,PLAT_SAVE,PLONG_SAVE,rfull_SAVE]= TCRM(lat,lon,ut,vt,ush,vsh,q,rr,VprofD,4000,1,30,nt);
    %save([savedir,num2str(n,'%04d'),'.mat'],'rain','PLAT_SAVE','PLONG_SAVE','rfull_SAVE','VprofD');
end

% [X,Y]=meshgrid(-75.8:0.05:-73.85,38.4:0.05:41.4);
% rrrr(1:61,1:40)=3;
% pcolor(X,Y,rrrr)
% shading interp
% 
% 
% 
%  rainfall = interp2(PLONG_SAVE(:,:,10)-360,PLAT_SAVE(:,:,10),rain(:,:,10),X,Y);
% 

deltax=10;
deltay=10;
dellatlong=0.05;

sortedArrlat = sort(lat(~isnan(lat)));
secondMinlat = sortedArrlat(2);
secondMaxlat = sortedArrlat(end-1);
sortedArrlon = sort(lon(~isnan(lon)));
secondMinlon = sortedArrlon(2);
secondMaxlon = sortedArrlon(end-1);
% build a frame
bxmin = floor(secondMinlon-deltax);
bxmax = floor(secondMaxlon+deltax);
bymin = floor(secondMinlat-deltay);
bymax = floor(secondMaxlat+deltay);
x =  bxmin:dellatlong:bxmax;
y = bymin:dellatlong:bymax;

rain_accumulated=zeros(sx,sy,1);
for i = 3:sizej-3
    rain_accumulated=rain_accumulated+rain(:,:,i);
end


figure(1)
rotated_rainfall = rot90(rain_accumulated, 1);
rotated_rainfall=flipud(rotated_rainfall);
imagesc(x,y,rotated_rainfall)
set(gca, 'YDir', 'normal');
[X1,Y1]=meshgrid(x,y);
ncfile = 'Land_sea_mask.nc';
lon_lsm = ncread(ncfile, 'longitude');
lat_lsm = ncread(ncfile, 'latitude');
lsm = ncread(ncfile, 'lsm');
lsm = lsm';
lat_lsm = flipud(lat_lsm);
lsm = flipud(lsm);
[X2, Y2] = meshgrid(x, y);
LSM_interp = interp2(lon_lsm, lat_lsm, lsm, X2, Y2, 'linear');
land_mask = double(LSM_interp > 0.5);
rotated_rainfall = rotated_rainfall .* land_mask;
contourf(X1,Y1,rotated_rainfall,linspace(0, 300, 20),'LineColor', 'none')

hold on;
plot(lon,lat,'Color','black','LineWidth', 2)
colorbar;
cmap = jet(40);
cmap = [1 1 1; cmap];
colormap(cmap);
caxis([0 500]);
grid on;
%ylim([27 33]);
%xlim([280 286]);
xlabel('Longitude');
ylabel('Latitude');    
grid("on");     
title('Accumulated Rainfall - Harvey (2017)');

%% save the land mask part
tol = 1e-4;

latindx1 = find(abs(PLAT_SAVE (1,:,4) - 28.7 ) < tol);
latindx2 = find(abs(PLAT_SAVE (1,:,4) - 31.2 ) < tol);
lonindx1 = find(abs(PLONG_SAVE(:,1,4) - 263.3) < tol);
lonindx2 = find(abs(PLONG_SAVE(:,1,4) - 266) < tol);

Phil_rain_Harvey = rain(lonindx1:lonindx2, latindx1:latindx2, :);
phil_lat = PLAT_SAVE(1, latindx1:latindx2, 4);
phil_lon = PLONG_SAVE(lonindx1:lonindx2, 1, 4);
[Phil_LON, Phil_LAT] = meshgrid(phil_lon, phil_lat);
lsm = ncread('Land_sea_mask.nc', 'lsm');
lat_lsm = ncread('Land_sea_mask.nc', 'latitude');
lon_lsm = ncread('Land_sea_mask.nc', 'longitude');
lsm = flipud(lsm');
lat_lsm = flipud(lat_lsm);
LSM_interp = interp2(lon_lsm, lat_lsm, lsm, Phil_LON, Phil_LAT, 'linear');
land_mask_small = double(LSM_interp > 0.5);
[nx, ny, nt] = size(Phil_rain_Harvey);
for t = 1:nt
    Phil_rain_Harvey(:,:,t) = Phil_rain_Harvey(:,:,t) .* land_mask_small';
end

save('Phil_rain_Harvey.mat', 'Phil_rain_Harvey');