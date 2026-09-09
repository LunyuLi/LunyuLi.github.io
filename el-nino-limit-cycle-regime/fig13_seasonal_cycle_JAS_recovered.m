clear;
clc;
%% GODAS sst
ncdisp('pottmp.1980.nc');
ncdisp('thflx.1980.nc');
SST1980=ncread('pottmp.1980.nc','pottmp');
SST1981=ncread('pottmp.1981.nc','pottmp');
SST1982=ncread('pottmp.1982.nc','pottmp');
SST1983=ncread('pottmp.1983.nc','pottmp');
SST1984=ncread('pottmp.1984.nc','pottmp');
SST1985=ncread('pottmp.1985.nc','pottmp');
SST1986=ncread('pottmp.1986.nc','pottmp');
SST1987=ncread('pottmp.1987.nc','pottmp');
SST1988=ncread('pottmp.1988.nc','pottmp');
SST1989=ncread('pottmp.1989.nc','pottmp');
SST1990=ncread('pottmp.1990.nc','pottmp');
SST1991=ncread('pottmp.1991.nc','pottmp');
SST1992=ncread('pottmp.1992.nc','pottmp');
SST1993=ncread('pottmp.1993.nc','pottmp');
SST1994=ncread('pottmp.1994.nc','pottmp');
SST1995=ncread('pottmp.1995.nc','pottmp');
SST1996=ncread('pottmp.1996.nc','pottmp');
SST1997=ncread('pottmp.1997.nc','pottmp');
SST1998=ncread('pottmp.1998.nc','pottmp');
SST1999=ncread('pottmp.1999.nc','pottmp');
SST2000=ncread('pottmp.2000.nc','pottmp');
SST2001=ncread('pottmp.2001.nc','pottmp');
SST2002=ncread('pottmp.2002.nc','pottmp');
SST2003=ncread('pottmp.2003.nc','pottmp');
SST2004=ncread('pottmp.2004.nc','pottmp');
SST2005=ncread('pottmp.2005.nc','pottmp');
SST2006=ncread('pottmp.2006.nc','pottmp');
SST2007=ncread('pottmp.2007.nc','pottmp');
SST2008=ncread('pottmp.2008.nc','pottmp');
SST2009=ncread('pottmp.2009.nc','pottmp');
SST2010=ncread('pottmp.2010.nc','pottmp');
SST2011=ncread('pottmp.2011.nc','pottmp');
SST2012=ncread('pottmp.2012.nc','pottmp');
SST2013=ncread('pottmp.2013.nc','pottmp');
SST2014=ncread('pottmp.2014.nc','pottmp');
SST2015=ncread('pottmp.2015.nc','pottmp');
SST2016=ncread('pottmp.2016.nc','pottmp');
SST2017=ncread('pottmp.2017.nc','pottmp');
SST2018=ncread('pottmp.2018.nc','pottmp');
SST2019=ncread('pottmp.2019.nc','pottmp');
SST2020=ncread('pottmp.2020.nc','pottmp');
SST2021=ncread('pottmp.2021.nc','pottmp');
SST2022=ncread('pottmp.2022.nc','pottmp');
SST2023=ncread('pottmp.2023.nc','pottmp');
SST2024=ncread('pottmp.2024.nc','pottmp');
SST2025=ncread('pottmp.2025.nc','pottmp');
sstlat=ncread('pottmp.2023.nc','lat');
sstlon=ncread('pottmp.2023.nc','lon');
level=ncread('pottmp.2023.nc','level');
SST=cat(4,SST1980,SST1981,SST1982,SST1983,SST1984,SST1985,SST1986,SST1987,SST1988,SST1989,SST1990,SST1991,SST1992,SST1993,SST1994,SST1995,SST1996,SST1997,SST1998,SST1999,SST2000,SST2001,SST2002,SST2003,SST2004,SST2005,SST2006,SST2007,SST2008,SST2009,SST2010,SST2011,SST2012,SST2013,SST2014,SST2015,SST2016,SST2017,SST2018,SST2019,SST2020,SST2021,SST2022,SST2023,SST2024,SST2025);
%% EEP SSTA
%  
target_lon = [155, 70];
converted_lon = 360 - target_lon;
lon_idx=find(sstlon>=converted_lon(1) & sstlon<=converted_lon(2));
lat_idx = find(sstlat >= -5 & sstlat <= 5);
for i=1:552
    EEPSST(:,:,i)=SST(lon_idx,lat_idx,1,i);
end

%
missing_value = -9.969209968386869e+36;  
tolerance = 1; 
missing_mask = abs(EEPSST - missing_value) < tolerance;
if any(missing_mask(:))
    % 
    num_missing = sum(missing_mask(:));
    %
    EEPSST(missing_mask) = NaN;
    % 
    validation = any(isnan(EEPSST(:)));
    assert(validation, 'Missing values were not converted to NaN.');
else
    disp('No missing values were detected.')
end
%
for i=1:552
    EEPSSTm(i)=mean(EEPSST(:,:,i),'all','omitnan');
end

for i=1:12
    climatology(i)=mean(EEPSSTm(i:12:552));
    EEPSSTA(i:12:552)=EEPSSTm(i:12:552)-climatology(i);
end
%
EEPSSTA_de=detrend(EEPSSTA);
%
EEPSSTA_de_win=EEPSSTA_de;
for i=2:551
    EEPSSTA_de_win(i)=mean(EEPSSTA_de(i-1:i+1));
end
%% GODAS SST gradient
sst_west_lon_idx = find(sstlon >= 130 & sstlon <= 180);
sst_east_lon_idx = find(sstlon >= 230 & sstlon <= 280);
sst_grad_lat_idx = find(sstlat >= -5 & sstlat <= 5);
SSTgradientm = nan(1, 552);

for i=1:552
    SSTwest = SST(sst_west_lon_idx, sst_grad_lat_idx, 1, i);
    SSTeast = SST(sst_east_lon_idx, sst_grad_lat_idx, 1, i);
    SSTwest(abs(SSTwest - missing_value) < tolerance) = NaN;
    SSTeast(abs(SSTeast - missing_value) < tolerance) = NaN;
    SSTgradientm(i) = mean(SSTwest, 'all', 'omitnan') - mean(SSTeast, 'all', 'omitnan');
end

for i=1:12
    climatologySSTgradient(i)=mean(SSTgradientm(i:12:552),'omitnan');
    SSTgradientA(i:12:552)=SSTgradientm(i:12:552)-climatologySSTgradient(i);
end

SSTgradientA_de=detrend(SSTgradientA);
%
SSTgradientA_de_win=SSTgradientA_de;
for i=2:551
    SSTgradientA_de_win(i)=mean(SSTgradientA_de(i-1:i+1));
end
%% GODAS western equatorial box maximum SST
GODAS_westbox_lon_idx = find(sstlon >= 120 & sstlon <= 205);
GODAS_westbox_lat_idx = find(sstlat >= -5 & sstlat <= 5);
GODAS_westbox_maxSSTm = nan(1, 552);

for i=1:552
    SSTwestbox = SST(GODAS_westbox_lon_idx, GODAS_westbox_lat_idx, 1, i);
    SSTwestbox(abs(SSTwestbox - missing_value) < tolerance) = NaN;
    GODAS_westbox_maxSSTm(i) = max(SSTwestbox, [], 'all', 'omitnan');
end
GODAS_westbox_maxSSTm=detrend(GODAS_westbox_maxSSTm)+mean(GODAS_westbox_maxSSTm);
GODAS_westbox_maxSSTcli = nan(1,12);
for i=1:12
    GODAS_westbox_maxSSTcli(i)=mean(GODAS_westbox_maxSSTm(i:12:552),'omitnan')-273.15;
end

% Release large GODAS SST arrays before loading the heat-flux fields.
clearvars -except EEPSSTA_de_win SSTgradientA_de_win ...
    GODAS_westbox_maxSSTcli converted_lon

%% GODASheatflux
heatflux1980=ncread('thflx.1980.nc','thflx');
heatflux1981=ncread('thflx.1981.nc','thflx');
heatflux1982=ncread('thflx.1982.nc','thflx');
heatflux1983=ncread('thflx.1983.nc','thflx');
heatflux1984=ncread('thflx.1984.nc','thflx');
heatflux1985=ncread('thflx.1985.nc','thflx');
heatflux1986=ncread('thflx.1986.nc','thflx');
heatflux1987=ncread('thflx.1987.nc','thflx');
heatflux1988=ncread('thflx.1988.nc','thflx');
heatflux1989=ncread('thflx.1989.nc','thflx');
heatflux1990=ncread('thflx.1990.nc','thflx');
heatflux1991=ncread('thflx.1991.nc','thflx');
heatflux1992=ncread('thflx.1992.nc','thflx');
heatflux1993=ncread('thflx.1993.nc','thflx');
heatflux1994=ncread('thflx.1994.nc','thflx');
heatflux1995=ncread('thflx.1995.nc','thflx');
heatflux1996=ncread('thflx.1996.nc','thflx');
heatflux1997=ncread('thflx.1997.nc','thflx');
heatflux1998=ncread('thflx.1998.nc','thflx');
heatflux1999=ncread('thflx.1999.nc','thflx');
heatflux2000=ncread('thflx.2000.nc','thflx');
heatflux2001=ncread('thflx.2001.nc','thflx');
heatflux2002=ncread('thflx.2002.nc','thflx');
heatflux2003=ncread('thflx.2003.nc','thflx');
heatflux2004=ncread('thflx.2004.nc','thflx');
heatflux2005=ncread('thflx.2005.nc','thflx');
heatflux2006=ncread('thflx.2006.nc','thflx');
heatflux2007=ncread('thflx.2007.nc','thflx');
heatflux2008=ncread('thflx.2008.nc','thflx');
heatflux2009=ncread('thflx.2009.nc','thflx');
heatflux2010=ncread('thflx.2010.nc','thflx');
heatflux2011=ncread('thflx.2011.nc','thflx');
heatflux2012=ncread('thflx.2012.nc','thflx');
heatflux2013=ncread('thflx.2013.nc','thflx');
heatflux2014=ncread('thflx.2014.nc','thflx');
heatflux2015=ncread('thflx.2015.nc','thflx');
heatflux2016=ncread('thflx.2016.nc','thflx');
heatflux2017=ncread('thflx.2017.nc','thflx');
heatflux2018=ncread('thflx.2018.nc','thflx');
heatflux2019=ncread('thflx.2019.nc','thflx');
heatflux2020=ncread('thflx.2020.nc','thflx');
heatflux2021=ncread('thflx.2021.nc','thflx');
heatflux2022=ncread('thflx.2022.nc','thflx');
heatflux2023=ncread('thflx.2023.nc','thflx');
heatflux2024=ncread('thflx.2024.nc','thflx');
heatflux2025=ncread('thflx.2025.nc','thflx');
heatfluxlat=ncread('thflx.2023.nc','lat');
heatfluxlon=ncread('thflx.2023.nc','lon');
heatflux=cat(3,heatflux1980,heatflux1981,heatflux1982,heatflux1983,heatflux1984,heatflux1985,heatflux1986,heatflux1987,heatflux1988,heatflux1989,heatflux1990,heatflux1991,heatflux1992,heatflux1993,heatflux1994,heatflux1995,heatflux1996,heatflux1997,heatflux1998,heatflux1999,heatflux2000,heatflux2001,heatflux2002,heatflux2003,heatflux2004,heatflux2005,heatflux2006,heatflux2007,heatflux2008,heatflux2009,heatflux2010,heatflux2011,heatflux2012,heatflux2013,heatflux2014,heatflux2015,heatflux2016,heatflux2017,heatflux2018,heatflux2019,heatflux2020,heatflux2021,heatflux2022,heatflux2023,heatflux2024,heatflux2025);
% 
lon_idx=find(heatfluxlon>=converted_lon(1) & heatfluxlon<=converted_lon(2));
lat_idx = find(heatfluxlat >= -5 & heatfluxlat <= 5);
for i=1:552
    EEPheatflux(:,:,i)=heatflux(lon_idx,lat_idx,i);
end
missing_value = -9.969209968386869e+36;  %
tolerance = 1; 
missing_mask = abs(EEPheatflux - missing_value) < tolerance;
if any(missing_mask(:))
    %
    num_missing = sum(missing_mask(:));
    
    %
    EEPheatflux(missing_mask) = NaN;
    
    %
    validation = any(isnan(EEPheatflux(:)));
    assert(validation, 'Missing values were not converted to NaN.');
else
    disp('No missing values were detected.')
end
%
for i=1:552
    EEPheatfluxm(i)=mean(EEPheatflux(:,:,i),'all','omitnan');
end
%
for i=1:12
    climatologyheatflux(i)=mean(EEPheatfluxm(i:12:552));
    EEPheatfluxA(i:12:552)=EEPheatfluxm(i:12:552)-climatologyheatflux(i);
end
%
EEPheatfluxA_de=detrend(EEPheatfluxA);
%
EEPheatfluxA_de_win=EEPheatfluxA_de;
for i=2:551
    EEPheatfluxA_de_win(i)=mean(EEPheatfluxA_de(i-1:i+1));
end

% Release large GODAS heat-flux arrays before loading the wind-stress fields.
clearvars -except EEPSSTA_de_win SSTgradientA_de_win ...
    GODAS_westbox_maxSSTcli EEPheatfluxA_de_win ...
    missing_value tolerance

%% GODAS uflx
uflx_years = 1980:2025;
uflx_nt = numel(uflx_years) * 12;
uflxlat = ncread('uflx.2023.nc','lat');
uflxlon = ncread('uflx.2023.nc','lon');
uflx_lon_idx = find(uflxlon >= 160 & uflxlon <= 200);
uflx_lat_idx = find(uflxlat >= -5 & uflxlat <= 5);
EEPuflxm = nan(1, uflx_nt);

for iy = 1:numel(uflx_years)
    fname = sprintf('uflx.%d.nc', uflx_years(iy));
    uflx_data = ncread(fname, 'uflx');
    missing_mask = abs(uflx_data - missing_value) < tolerance;
    if any(missing_mask(:))
        uflx_data(missing_mask) = NaN;
    end

    for im = 1:12
        it = (iy - 1) * 12 + im;
        EEPuflxm(it) = mean(uflx_data(uflx_lon_idx, uflx_lat_idx, im), 'all', 'omitnan');
    end
end

for i=1:12
    climatologyuflx(i)=mean(EEPuflxm(i:12:uflx_nt),'omitnan');
    EEPuflxA(i:12:uflx_nt)=EEPuflxm(i:12:uflx_nt)-climatologyuflx(i);
end

EEPuflxA_de=detrend(EEPuflxA);
EEPuflxA_de_win=EEPuflxA_de;
for i=2:551
    EEPuflxA_de_win(i)=mean(EEPuflxA_de(i-1:i+1));
end
% %% GODAS
% h1980=ncread('dbss_obml.1980.nc','dbss_obml');
% h1981=ncread('dbss_obml.1981.nc','dbss_obml');
% h1982=ncread('dbss_obml.1982.nc','dbss_obml');
% h1983=ncread('dbss_obml.1983.nc','dbss_obml');
% h1984=ncread('dbss_obml.1984.nc','dbss_obml');
% h1985=ncread('dbss_obml.1985.nc','dbss_obml');
% h1986=ncread('dbss_obml.1986.nc','dbss_obml');
% h1987=ncread('dbss_obml.1987.nc','dbss_obml');
% h1988=ncread('dbss_obml.1988.nc','dbss_obml');
% h1989=ncread('dbss_obml.1989.nc','dbss_obml');
% h1990=ncread('dbss_obml.1990.nc','dbss_obml');
% h1991=ncread('dbss_obml.1991.nc','dbss_obml');
% h1992=ncread('dbss_obml.1992.nc','dbss_obml');
% h1993=ncread('dbss_obml.1993.nc','dbss_obml');
% h1994=ncread('dbss_obml.1994.nc','dbss_obml');
% h1995=ncread('dbss_obml.1995.nc','dbss_obml');
% h1996=ncread('dbss_obml.1996.nc','dbss_obml');
% h1997=ncread('dbss_obml.1997.nc','dbss_obml');
% h1998=ncread('dbss_obml.1998.nc','dbss_obml');
% h1999=ncread('dbss_obml.1999.nc','dbss_obml');
% h2000=ncread('dbss_obml.2000.nc','dbss_obml');
% h2001=ncread('dbss_obml.2001.nc','dbss_obml');
% h2002=ncread('dbss_obml.2002.nc','dbss_obml');
% h2003=ncread('dbss_obml.2003.nc','dbss_obml');
% h2004=ncread('dbss_obml.2004.nc','dbss_obml');
% h2005=ncread('dbss_obml.2005.nc','dbss_obml');
% h2006=ncread('dbss_obml.2006.nc','dbss_obml');
% h2007=ncread('dbss_obml.2007.nc','dbss_obml');
% h2008=ncread('dbss_obml.2008.nc','dbss_obml');
% h2009=ncread('dbss_obml.2009.nc','dbss_obml');
% h2010=ncread('dbss_obml.2010.nc','dbss_obml');
% h2011=ncread('dbss_obml.2011.nc','dbss_obml');
% h2012=ncread('dbss_obml.2012.nc','dbss_obml');
% h2013=ncread('dbss_obml.2013.nc','dbss_obml');
% h2014=ncread('dbss_obml.2014.nc','dbss_obml');
% h2015=ncread('dbss_obml.2015.nc','dbss_obml');
% h2016=ncread('dbss_obml.2016.nc','dbss_obml');
% h2017=ncread('dbss_obml.2017.nc','dbss_obml');
% h2018=ncread('dbss_obml.2018.nc','dbss_obml');
% h2019=ncread('dbss_obml.2019.nc','dbss_obml');
% h2020=ncread('dbss_obml.2020.nc','dbss_obml');
% h2021=ncread('dbss_obml.2021.nc','dbss_obml');
% h2022=ncread('dbss_obml.2022.nc','dbss_obml');
% h2023=ncread('dbss_obml.2023.nc','dbss_obml');
% h2024=ncread('dbss_obml.2024.nc','dbss_obml');
% h2025=ncread('dbss_obml.2025.nc','dbss_obml');
% h=cat(3,h1980,h1981,h1982,h1983,h1984,h1985,h1986,h1987,h1988,h1989,h1990,h1991,h1992,h1993,h1994,h1995,h1996,h1997,h1998,h1999,h2000,h2001,h2002,h2003,h2004,h2005,h2006,h2007,h2008,h2009,h2010,h2011,h2012,h2013,h2014,h2015,h2016,h2017,h2018,h2019,h2020,h2021,h2022,h2023,h2024,h2025);
% % ä¸œèµ¤é“å¤ªå¹³æ´‹
% lon_idx=find(heatfluxlon>=converted_lon(1) & heatfluxlon<=converted_lon(2));
% lat_idx = find(heatfluxlat >= -5 & heatfluxlat <= 5);
% for i=1:552
%     EEPh(:,:,i)=h(lon_idx,lat_idx,i);
% end
% missing_value = -9.969209968386869e+36;  % æ ‡å‡†ç¼ºçœå€?
% tolerance = 1; 
% missing_mask = abs(EEPh - missing_value) < tolerance;
% if any(missing_mask(:))
%     % æ˜¾ç¤ºæ›¿æ¢ä¿¡æ¯
%     num_missing = sum(missing_mask(:));
%     fprintf('å‘çŽ°ç¼ºçœå€?%d ä¸ªï¼Œå·²æ›¿æ¢ä¸ºNaN\n', num_missing);
% 
%     % æ‰§è¡Œæ›¿æ¢æ“ä½œ
%     EEPh(missing_mask) = NaN;
% 
%     % å¯é€‰ï¼šéªŒè¯æ›¿æ¢ç»“æžœ
%     validation = any(isnan(EEPh(:)));
%     assert(validation, 'æ›¿æ¢éªŒè¯å¤±è´¥ï¼šæœªæ£€æµ‹åˆ°NaNå€?);
% else
%     disp('æœªæ£€æµ‹åˆ°ç¼ºçœå€?)
% end
% %åŒºåŸŸå¹³å‡
% for i=1:552
%     EEPhm(i)=mean(EEPh(:,:,i),'all','omitnan');
% end
% for i=1:12
%     climatologyh(i)=mean(EEPhm(i:12:552));
% end

% Release GODAS input fields and intermediate arrays before loading SODA data.
clearvars -except EEPSSTA_de_win SSTgradientA_de_win ...
    GODAS_westbox_maxSSTcli EEPheatfluxA_de_win EEPuflxA_de_win

%% SODA 331heatflux
nh=ncread('surface_heat_flux.nc', 'nh');
missingValue = ncreadatt('surface_heat_flux.nc', 'nh', 'missing_value');
fillValue = ncreadatt('surface_heat_flux.nc', 'nh', '_FillValue');
nh(nh == missingValue | nh == fillValue) = NaN;
% 整个赤道太平洋海表净热通量异常
EPnh=nh;
for i=1:432
    EPnh1(i)=mean(EPnh(:,:,i),'all','omitnan');
end
for i=1:12
    EPnha(i:12:432)=EPnh1(i:12:432)-mean(EPnh1(i:12:432));
end
%% SODA SST
lon  = ncread('potential_temperature.nc', 'lon');
lat  = ncread('potential_temperature.nc', 'lat');
lev  = ncread('potential_temperature.nc', 'lev');
temp = ncread('potential_temperature.nc', 'temp');
time = ncread('potential_temperature.nc', 'time');
% SST
sst = temp(:, :, 1, :);
sst = reshape(sst, size(temp, 1), size(temp, 2), size(temp, 4));
missingValue = ncreadatt('potential_temperature.nc', 'temp', 'missing_value');
fillValue = ncreadatt('potential_temperature.nc', 'temp', '_FillValue');
sst(sst == missingValue | sst == fillValue) = NaN;
equatorialLatMask = lat >= -5 & lat <= 5;
EPsst=sst(:,equatorialLatMask,:);
for i=1:432
    EPsst1(i)=mean(EPsst(:,:,i),'all','omitnan');
end
for i=1:12
    EPssta(i:12:432)=EPsst1(i:12:432)-mean(EPsst1(i:12:432));
end
%% SODA zonal wind stress
CEP_zwslon  = ncread('CEP_zonal_wind_stress.nc', 'lon');
CEP_zwslat  = ncread('CEP_zonal_wind_stress.nc', 'lat');
CEP_zws = ncread('CEP_zonal_wind_stress.nc', 'taux');
CEP_zwsmissingValue = ncreadatt('CEP_zonal_wind_stress.nc', 'taux', 'missing_value');
CEP_zwsfillValue = ncreadatt('CEP_zonal_wind_stress.nc', 'taux', '_FillValue');
CEP_zws(CEP_zws == CEP_zwsmissingValue | CEP_zws == CEP_zwsfillValue) = NaN;
for i=1:432
    CEP_zwsm(i)=mean(CEP_zws(:,:,i),'all','omitnan');
end
% 取反方向
CEP_zwsmreverse=-CEP_zwsm;
for i=1:12
    CEP_zwsa(i:12:432)=CEP_zwsmreverse(i:12:432)-mean(CEP_zwsmreverse(i:12:432));
end
%% SODA SST gradient
WEPsst=sst(1:170,equatorialLatMask,:);
EEPsst=sst(171:340,equatorialLatMask,:);
for i=1:432
    WEPsstm(i)=mean(WEPsst(:,:,i),'all','omitnan');
    EEPsstm(i)=mean(EEPsst(:,:,i),'all','omitnan');
end
zonal_contrast=WEPsstm-EEPsstm;
for i=1:12
    zonal_contrasta(i:12:432)=zonal_contrast(i:12:432)-mean(zonal_contrast(i:12:432));
end

% Release SODA input fields and intermediate arrays before loading ORAS5 data.
clearvars -except EEPSSTA_de_win SSTgradientA_de_win ...
    GODAS_westbox_maxSSTcli EEPheatfluxA_de_win EEPuflxA_de_win ...
    EPnha EPssta CEP_zwsa zonal_contrasta ...
    sst lon lat equatorialLatMask

%% SODA western equatorial box maximum SST
SODA_westbox_lon_idx = find(lon >= 120 & lon <= 205);
SODA_westbox_maxSSTm = nan(1, size(sst,3));

for i=1:size(sst,3)
    SODA_westbox_sst = sst(SODA_westbox_lon_idx, equatorialLatMask, i);
    SODA_westbox_maxSSTm(i) = max(SODA_westbox_sst, [], 'all', 'omitnan');
end

SODA_westbox_maxSSTm = detrend(SODA_westbox_maxSSTm) + ...
    mean(SODA_westbox_maxSSTm, 'omitnan');
SODA_westbox_maxSSTcli = nan(1,12);
for i=1:12
    SODA_westbox_maxSSTcli(i) = ...
        mean(SODA_westbox_maxSSTm(i:12:end), 'omitnan');
end

clear sst lon lat equatorialLatMask SODA_westbox_lon_idx SODA_westbox_sst

%% ORAS5 heatflux
%
t = datetime(1980,1,1):calmonths(1):datetime(2014,12,1);
nt = numel(t);
%
fname0 = sprintf( ...
    'sohefldo_control_monthly_highres_2D_%s_CONS_v0.1.nc', ...
    datestr(t(1),'yyyymm'));

tmp = ncread(fname0,'sohefldo');
[nx, ny, ~] = size(tmp);
nhfcons = nan(nx, ny, nt, 'single');
%
fillvalue = 9.969209968386869e+36;
% 
for it = 1:nt
    fname = sprintf( ...
        'sohefldo_control_monthly_highres_2D_%s_CONS_v0.1.nc', ...
        datestr(t(it),'yyyymm'));

    data = ncread(fname,'sohefldo');
    data = single(data(:,:,1));
    % 
    data(data == fillvalue) = NaN;
    nhfcons(:,:,it) = data;
end

t1 = datetime(2015,1,1):calmonths(1):datetime(2025,12,1);
nt = numel(t1);
% 
fname0 = sprintf( ...
    'sohefldo_control_monthly_highres_2D_%s_OPER_v0.1.nc', ...
    datestr(t1(1),'yyyymm'));
tmp = ncread(fname0,'sohefldo');
[nx, ny, ~] = size(tmp);
nhfoper = nan(nx, ny, nt, 'single');
% 
fillvalue = 9.969209968386869e+36;
% 
for it = 1:nt
    fname = sprintf( ...
        'sohefldo_control_monthly_highres_2D_%s_OPER_v0.1.nc', ...
        datestr(t1(it),'yyyymm'));

    data = ncread(fname,'sohefldo');
    data = single(data(:,:,1));
    % 
    data(data == fillvalue) = NaN;
    nhfoper(:,:,it) = data;
end
nhf=cat(3,nhfcons,nhfoper);
nhf_lat=ncread('sohefldo_control_monthly_highres_2D_198001_CONS_v0.1.nc','nav_lat');
nhf_lon=ncread('sohefldo_control_monthly_highres_2D_198001_CONS_v0.1.nc','nav_lon');

mask = (nhf_lat >= -5 & nhf_lat <= 5) & ...
       (nhf_lon >= -155 & nhf_lon <= -70);
for i=1:552
    nhft=nhf(:,:,i);
    ORAS5_nhf(i)=mean(nhft(mask),'omitnan');
end

for i=1:12
    climatologyhf_ORAS5(i)=mean(ORAS5_nhf(i:12:552));
    ORAS5_nhfa(i:12:552)=ORAS5_nhf(i:12:552)-climatologyhf_ORAS5(i);
end
%
ORAS5_nhfa_de=detrend(ORAS5_nhfa);
%
ORAS5_nhfa_de_win=ORAS5_nhfa_de;
for i=2:551
    ORAS5_nhfa_de_win(i)=mean(ORAS5_nhfa_de(i-1:i+1));
end
%% ORAS5 SST
t = datetime(1980,1,1):calmonths(1):datetime(2014,12,1);
nt = numel(t);
% 
fname0 = sprintf( ...
    'sosstsst_control_monthly_highres_2D_%s_CONS_v0.1.nc', ...
    datestr(t(1),'yyyymm'));
tmp = ncread(fname0,'sosstsst');
[nx, ny, ~] = size(tmp);
sstcons = nan(nx, ny, nt, 'single');
%
fillvalue = 9.969209968386869e+36;
for it = 1:nt
    fname = sprintf( ...
        'sosstsst_control_monthly_highres_2D_%s_CONS_v0.1.nc', ...
        datestr(t(it),'yyyymm'));

    data = ncread(fname,'sosstsst');
    data = single(data(:,:,1));
    %
    data(data == fillvalue) = NaN;
    sstcons(:,:,it) = data;
end

t1 = datetime(2015,1,1):calmonths(1):datetime(2025,12,1);
nt = numel(t1);
% 
fname0 = sprintf( ...
    'sosstsst_control_monthly_highres_2D_%s_OPER_v0.1.nc', ...
    datestr(t1(1),'yyyymm'));
tmp = ncread(fname0,'sosstsst');
[nx, ny, ~] = size(tmp);
nhfoper = nan(nx, ny, nt, 'single');
% 
fillvalue = 9.969209968386869e+36;
%
for it = 1:nt
    fname = sprintf( ...
        'sosstsst_control_monthly_highres_2D_%s_OPER_v0.1.nc', ...
        datestr(t1(it),'yyyymm'));

    data = ncread(fname,'sosstsst');
    data = single(data(:,:,1));
    % 
    data(data == fillvalue) = NaN;
    sstoper(:,:,it) = data;
end
sst=cat(3,sstcons,sstoper);
sst_lat=ncread('sosstsst_control_monthly_highres_2D_198001_CONS_v0.1.nc','nav_lat');
sst_lon=ncread('sosstsst_control_monthly_highres_2D_198001_CONS_v0.1.nc','nav_lon');

mask = (sst_lat >= -5 & sst_lat <= 5) & ...
       (sst_lon >= -155 & sst_lon <= -70);
for i=1:552
    sstt=sst(:,:,i);
    ORAS5_sst(i)=mean(sstt(mask),'omitnan');
end

for i=1:12
    climatologysst_ORAS5(i)=mean(ORAS5_sst(i:12:552));
    ORAS5_ssta(i:12:552)=ORAS5_sst(i:12:552)-climatologysst_ORAS5(i);
end

ORAS5_ssta_de=detrend(ORAS5_ssta);

ORAS5_ssta_de_win=ORAS5_ssta_de;
for i=2:551
    ORAS5_ssta_de_win(i)=mean(ORAS5_ssta_de(i-1:i+1));
end

%% ORAS5 SST gradient
sst_lon360 = mod(sst_lon, 360);
ORAS5_sst_west_mask = (sst_lat >= -5 & sst_lat <= 5) & ...
                      (sst_lon360 >= 130 & sst_lon360 <= 180);
ORAS5_sst_east_mask = (sst_lat >= -5 & sst_lat <= 5) & ...
                      (sst_lon360 >= 230 & sst_lon360 <= 280);
ORAS5_SSTgradientm = nan(1, 552);

for i=1:552
    sstt=sst(:,:,i);
    ORAS5_SSTgradientm(i)=mean(sstt(ORAS5_sst_west_mask),'omitnan') - ...
                          mean(sstt(ORAS5_sst_east_mask),'omitnan');
end

ORAS5_SSTgradientcli = nan(1,12);
ORAS5_SSTgradientA = nan(1,552);
for i=1:12
    ORAS5_SSTgradientcli(i)=mean(ORAS5_SSTgradientm(i:12:552),'omitnan');
    ORAS5_SSTgradientA(i:12:552)=ORAS5_SSTgradientm(i:12:552)-ORAS5_SSTgradientcli(i);
end

ORAS5_SSTgradientA_de=detrend(ORAS5_SSTgradientA);
ORAS5_SSTgradientA_de_win=ORAS5_SSTgradientA_de;
for i=2:551
    ORAS5_SSTgradientA_de_win(i)=mean(ORAS5_SSTgradientA_de(i-1:i+1));
end
%% ORAS5 western equatorial box maximum SST
ORAS5_westbox_mask = (sst_lat >= -5 & sst_lat <= 5) & ...
                     (sst_lon360 >= 120 & sst_lon360 <= 205);
ORAS5_westbox_maxSSTm = nan(1,552);

for i=1:552
    sstt=sst(:,:,i);
    ORAS5_westbox_maxSSTm(i)=max(sstt(ORAS5_westbox_mask), [], 'all', 'omitnan');
end

ORAS5_westbox_maxSSTm=detrend(ORAS5_westbox_maxSSTm)+mean(ORAS5_westbox_maxSSTm);
ORAS5_westbox_maxSSTcli = nan(1,12);
for i=1:12
    ORAS5_westbox_maxSSTcli(i)=mean(ORAS5_westbox_maxSSTm(i:12:552),'omitnan');
end

%% ORAS5 zonal wind stress
ORAS5_taux_time = datetime(1980,1,1):calmonths(1):datetime(2025,12,1);
ORAS5_taux_nt = numel(ORAS5_taux_time);
ORAS5_taux = nan(1, ORAS5_taux_nt);
fillvalue = 9.969209968386869e+36;

taux_lat = ncread('sozotaux_control_monthly_highres_2D_198001_CONS_v0.1.nc','nav_lat');
taux_lon = ncread('sozotaux_control_monthly_highres_2D_198001_CONS_v0.1.nc','nav_lon');
taux_lon360 = mod(taux_lon, 360);
mask = (taux_lat >= -5 & taux_lat <= 5) & ...
       (taux_lon360 >= 160 & taux_lon360 <= 200);

for it = 1:ORAS5_taux_nt
    if ORAS5_taux_time(it) < datetime(2015,1,1)
        ORAS5_taux_stream = 'CONS';
    else
        ORAS5_taux_stream = 'OPER';
    end

    fname = sprintf( ...
        'sozotaux_control_monthly_highres_2D_%s_%s_v0.1.nc', ...
        datestr(ORAS5_taux_time(it),'yyyymm'), ORAS5_taux_stream);

    data = ncread(fname,'sozotaux');
    data = single(data(:,:,1));
    data(data == fillvalue) = NaN;
    ORAS5_taux(it) = mean(data(mask),'omitnan');
end

climatologytaux_ORAS5 = nan(1,12);
ORAS5_tauxa = nan(1, ORAS5_taux_nt);
for i=1:12
    climatologytaux_ORAS5(i)=mean(ORAS5_taux(i:12:ORAS5_taux_nt),'omitnan');
    ORAS5_tauxa(i:12:ORAS5_taux_nt)=ORAS5_taux(i:12:ORAS5_taux_nt)-climatologytaux_ORAS5(i);
end

ORAS5_tauxa_de=detrend(ORAS5_tauxa);
ORAS5_tauxa_de_win=ORAS5_tauxa_de;
for i=2:ORAS5_taux_nt-1
    ORAS5_tauxa_de_win(i)=mean(ORAS5_tauxa_de(i-1:i+1));
end

% Release ORAS5 input fields and intermediate arrays before plotting.
clearvars -except EEPSSTA_de_win SSTgradientA_de_win ...
    GODAS_westbox_maxSSTcli EEPheatfluxA_de_win EEPuflxA_de_win ...
    EPnha EPssta CEP_zwsa zonal_contrasta SODA_westbox_maxSSTcli ...
    ORAS5_nhfa_de_win ORAS5_ssta_de_win ORAS5_SSTgradientA_de_win ...
    ORAS5_westbox_maxSSTcli ORAS5_tauxa_de_win

% %% ORAS5 æ··åˆå±‚æ·±åº?
% t = datetime(1980,1,1):calmonths(1):datetime(2014,12,1);
% nt = numel(t);
% % è¯»å–ç¬¬ä¸€ä¸ªæ–‡ä»¶ï¼Œç¡®å®šç»´åº¦
% fname0 = sprintf( ...
%     'somxl030_control_monthly_highres_2D_%s_CONS_v0.1.nc', ...
%     datestr(t(1),'yyyymm'));
% tmp = ncread(fname0,'somxl030');
% [nx, ny, ~] = size(tmp);
% mldcons = nan(nx, ny, nt, 'single');
% % ç¼ºæµ‹å€?
% fillvalue = 9.969209968386869e+36;
% for it = 1:nt
%     fname = sprintf( ...
%         'somxl030_control_monthly_highres_2D_%s_CONS_v0.1.nc', ...
%         datestr(t(it),'yyyymm'));
%     data = ncread(fname,'somxl030');
%     data = single(data(:,:,1));
%     % ç¼ºæµ‹å€¼å¤„ç?
%     data(data == fillvalue) = NaN;
%     mldcons(:,:,it) = data;
% end
% 
% t1 = datetime(2015,1,1):calmonths(1):datetime(2025,12,1);
% nt = numel(t1);
% % è¯»å–ç¬¬ä¸€ä¸ªæ–‡ä»¶ï¼Œç¡®å®šç»´åº¦
% fname0 = sprintf( ...
%     'somxl030_control_monthly_highres_2D_%s_OPER_v0.1.nc', ...
%     datestr(t1(1),'yyyymm'));
% tmp = ncread(fname0,'somxl030');
% [nx, ny, ~] = size(tmp);
% nhfoper = nan(nx, ny, nt, 'single');
% % ç¼ºæµ‹å€?
% fillvalue = 9.969209968386869e+36;
% % ä¸»å¾ªçŽ?
% for it = 1:nt
%     fname = sprintf( ...
%         'somxl030_control_monthly_highres_2D_%s_OPER_v0.1.nc', ...
%         datestr(t1(it),'yyyymm'));
% 
%     data = ncread(fname,'somxl030');
%     data = single(data(:,:,1));
%     % ç¼ºæµ‹å€¼å¤„ç?
%     data(data == fillvalue) = NaN;
%     mldoper(:,:,it) = data;
% end
% mld=cat(3,mldcons,mldoper);
% mld_lat=ncread('somxl030_control_monthly_highres_2D_198001_CONS_v0.1.nc','nav_lat');
% mld_lon=ncread('somxl030_control_monthly_highres_2D_198001_CONS_v0.1.nc','nav_lon');
% 
% %ä¸œèµ¤é“å¤ªå¹³æ´‹åŒºåŸŸå¹³å‡
% mask = (mld_lat >= -5 & mld_lat <= 5) & ...
%        (mld_lon >= -155 & mld_lon <= -70);
% for i=1:552
%     mldt=mld(:,:,i);
%     ORAS5_mld(i)=mean(mldt(mask),'omitnan');
% end
% %è®¡ç®—æ°”å€™æ€å­£èŠ‚å¾ªçŽ¯å’Œå¹´é™…å¼‚å¸¸
% for i=1:12
%     climatologymld_ORAS5(i)=mean(ORAS5_mld(i:12:552));
% end
% 
% %% ECCO SST (1992-2017)
% ncdisp('SST_ECCO.nc');
% ECCOSST=ncread('SST_ECCO.nc','theta');
% ECCOSST1=reshape(ECCOSST,170,20,312);
% missing_value = 0;  % æ ‡å‡†ç¼ºçœå€?
% tolerance = 0.1; 
% missing_mask = abs(ECCOSST1 - missing_value) < tolerance;
% if any(missing_mask(:))
%     % æ˜¾ç¤ºæ›¿æ¢ä¿¡æ¯
%     num_missing = sum(missing_mask(:));
%     fprintf('å‘çŽ°ç¼ºçœå€?%d ä¸ªï¼Œå·²æ›¿æ¢ä¸ºNaN\n', num_missing);
% 
%     % æ‰§è¡Œæ›¿æ¢æ“ä½œ
%     ECCOSST1(missing_mask) = NaN;
% 
%     % å¯é€‰ï¼šéªŒè¯æ›¿æ¢ç»“æžœ
%     validation = any(isnan(ECCOSST1(:)));
%     assert(validation, 'æ›¿æ¢éªŒè¯å¤±è´¥ï¼šæœªæ£€æµ‹åˆ°NaNå€?);
% else
%     disp('æœªæ£€æµ‹åˆ°ç¼ºçœå€?)
% end
% %åŒºåŸŸå¹³å‡
% for i=1:312
%     ECCOSST1m(i)=mean(ECCOSST1(:,:,i),'all','omitnan');
% end
% %å‡åŽ»å­£èŠ‚å¾ªçŽ¯
% for i=1:12
%     ECCOSSTcli(i)=mean(ECCOSST1m(i:12:312));
%     ECCOSSTA(i:12:312)=ECCOSST1m(i:12:312)-ECCOSSTcli(i);
% end
% %ä¸‰ä¸ªæœˆæ»‘åŠ¨å¹³å?
% % for i=2:311
% %     ECCOSSTA(i)=mean(ECCOSSTA(i-1:i+1));
% % end
% %% ECCOè¾å°„é€šé‡
% ncdisp('eepheatflux_ECCO.nc');
% ECCOhf=ncread('eepheatflux_ECCO.nc','oceqnet');
% ECCOhf1=reshape(ECCOhf,170,20,312);
% missing_value = 0;  % æ ‡å‡†ç¼ºçœå€?
% tolerance = 0.1; 
% missing_mask = abs(ECCOhf1 - missing_value) < tolerance;
% if any(missing_mask(:))
%     % æ˜¾ç¤ºæ›¿æ¢ä¿¡æ¯
%     num_missing = sum(missing_mask(:));
%     fprintf('å‘çŽ°ç¼ºçœå€?%d ä¸ªï¼Œå·²æ›¿æ¢ä¸ºNaN\n', num_missing);
% 
%     % æ‰§è¡Œæ›¿æ¢æ“ä½œ
%     ECCOhf1(missing_mask) = NaN;
% 
%     % å¯é€‰ï¼šéªŒè¯æ›¿æ¢ç»“æžœ
%     validation = any(isnan(ECCOhf1(:)));
%     assert(validation, 'æ›¿æ¢éªŒè¯å¤±è´¥ï¼šæœªæ£€æµ‹åˆ°NaNå€?);
% else
%     disp('æœªæ£€æµ‹åˆ°ç¼ºçœå€?)
% end
% %åŒºåŸŸå¹³å‡
% for i=1:312
%     ECCOhf1m(i)=mean(ECCOhf1(:,:,i),'all','omitnan');
% end
% %å‡åŽ»å­£èŠ‚å¾ªçŽ¯
% for i=1:12
%     ECCOhfcli(i)=mean(ECCOhf1m(i:12:312));
%     ECCOhfA(i:12:312)=ECCOhf1m(i:12:312)-ECCOhfcli(i);
% end
% %% ECCOæ··åˆå±‚æ·±åº?
% % ncdisp("ECCOmixeddepth.nc");
% % lon=ncread('ECCOmixeddepth.nc','lon');
% % ECCOdepth=ncread('ECCOmixeddepth.nc','mxldepth');
% % %åŒºåŸŸå¹³å‡
% % for i=1:312
% %     ECCOdepthm(i)=mean(ECCOdepth(:,:,i),'all','omitnan');
% % end
% % %å‡åŽ»å­£èŠ‚å¾ªçŽ¯
% % for i=1:12
% %     ECCOdepthcli(i)=mean(ECCOdepthm(i:12:312));
% % end
%%
% ---- Global graphics settings ----
set(groot,'defaultAxesFontName','Times New Roman');
set(groot,'defaultTextFontName','Times New Roman');
set(groot,'defaultAxesFontSize',14);
set(groot,'defaultAxesLineWidth',1.0);
set(groot,'defaultLineLineWidth',1.8);
set(groot,'defaultLineMarkerSize',6);
set(groot,'defaultFigureColor','w');

% ---- Colors ----
c1 = [0.0000, 0.4470, 0.7410];   % GODAS blue
c2 = [0.8500, 0.3250, 0.0980];   % orange-red
c3 = [0.4660, 0.6740, 0.1880];   % green

month_label_short = {'J','A','S','O','N','D','J','F','M','A','M','J'};
month_label_full  = {'Jul','Aug','Sep','Oct','Nov','Dec','Jan','Feb','Mar','Apr','May','Jun'};

% ---- Unified font sizes ----
fs_axis  = 13;
fs_label = 14;
fs_title = 14;
fs_main  = 20;

% Linear regression for damping coefficient
for i = 1:12
    y = EEPheatfluxA_de_win(i:12:552)';
    x = EEPSSTA_de_win(i:12:552)';
    valid = isfinite(x) & isfinite(y);
    x = x(valid); y = y(valid);
    [GODASb(i), GODASbint(i,:)] = regress(y, x);

    y1 = EPnha(i:12:432)';
    x1 = EPssta(i:12:432)';
    valid = isfinite(x1) & isfinite(y1);
    x1 = x1(valid); y1 = y1(valid);
    [SODAb(i), SODAbint(i,:)] = regress(y1, x1);

    y2 = ORAS5_nhfa_de_win(i:12:552)';
    x2 = ORAS5_ssta_de_win(i:12:552)';
    valid = isfinite(x2) & isfinite(y2);
    x2 = x2(valid); y2 = y2(valid);
    [ORAS5b(i), ORAS5bint(i,:)] = regress(y2, x2);
end

rho = 1025;
Cp  = 4090;

GODASsec = abs(GODASb) / 50 / rho / Cp;
SODAsec  = abs(SODAb)  / 50 / rho / Cp;
ORAS5sec = abs(ORAS5b) / 50 / rho / Cp;

GODASerr_low  = (GODASbint(:,2)' - GODASb) * 0; % å…ˆå ä½ï¼Œä¸‹é¢é‡æ–°å®šä¹‰
GODASerr_high = GODASerr_low;
SODAerr_low   = GODASerr_low;
SODAerr_high  = GODASerr_low;
ORAS5err_low  = GODASerr_low;
ORAS5err_high = GODASerr_low;

% asymmetric error bars
GODASerr_low  = (GODASb - GODASbint(:,1)') / 50 / rho / Cp;
GODASerr_high = (GODASbint(:,2)' - GODASb) / 50 / rho / Cp;
SODAerr_low   = (SODAb - SODAbint(:,1)') / 50 / rho / Cp;
SODAerr_high  = (SODAbint(:,2)' - SODAb) / 50 / rho / Cp;
ORAS5err_low  = (ORAS5b - ORAS5bint(:,1)') / 50 / rho / Cp;
ORAS5err_high = (ORAS5bint(:,2)' - ORAS5b) / 50 / rho / Cp;

% convert to 10^-8 s^-1
GODASsec_1e8      = GODASsec * 1e8;
GODASerr_low_1e8  = GODASerr_low * 1e8;
GODASerr_high_1e8 = GODASerr_high * 1e8;

SODAsec_1e8       = SODAsec * 1e8;
SODAerr_low_1e8   = SODAerr_low * 1e8;
SODAerr_high_1e8  = SODAerr_high * 1e8;

ORAS5sec_1e8      = ORAS5sec * 1e8;
ORAS5err_low_1e8  = ORAS5err_low * 1e8;
ORAS5err_high_1e8 = ORAS5err_high * 1e8;

% linear regression for coupling strength
for i = 1:12
    y = EEPuflxA_de_win(i:12:552)';
    x = SSTgradientA_de_win(i:12:552)';
    valid = isfinite(x) & isfinite(y);
    x = x(valid); y = y(valid);
    [GODAScouplingb(i), GODAScouplingbint(i,:)] = regress(y, x);
end
GODAScouplingb=-GODAScouplingb;
GODAScouplingbint=-GODAScouplingbint;
for i = 1:12
    y = CEP_zwsa(i:12:432)';
    x = zonal_contrasta(i:12:432)';
    valid = isfinite(x) & isfinite(y);
    x = x(valid); y = y(valid);
    [SODAcouplingb(i), SODAcouplingbint(i,:)] = regress(y, x);
end
for i = 1:12
    y = ORAS5_tauxa_de_win(i:12:552)';
    x = ORAS5_SSTgradientA_de_win(i:12:552)';
    valid = isfinite(x) & isfinite(y);
    x = x(valid); y = y(valid);
    [ORAS5couplingb(i), ORAS5couplingbint(i,:)] = regress(y, x);
end
ORAS5couplingb=-ORAS5couplingb;
ORAS5couplingbint=-ORAS5couplingbint;

% convert dynamic coupling strength to 10^-3 N m^-2 K^-1
coupling_scale = 1e3;
GODAScouplingb = GODAScouplingb * coupling_scale;
GODAScouplingbint = GODAScouplingbint * coupling_scale;
SODAcouplingb = SODAcouplingb * coupling_scale;
SODAcouplingbint = SODAcouplingbint * coupling_scale;
ORAS5couplingb = ORAS5couplingb * coupling_scale;
ORAS5couplingbint = ORAS5couplingbint * coupling_scale;

% Time axis
t1 = 1980:1/12:2026-1/12;
t2 = 1980:1/12:2016-1/12;

fig = figure('Position',[80,40,1280,980],'Color','w');
%figure1
tl = tiledlayout(2,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');
ax1 = nexttile(1);
xplot = 1:12;

yplot = [GODASsec_1e8(7:12), GODASsec_1e8(1:6)];
elow  = [GODASerr_low_1e8(7:12), GODASerr_low_1e8(1:6)];
ehigh = [GODASerr_high_1e8(7:12), GODASerr_high_1e8(1:6)];
errorbar(xplot, yplot, elow, ehigh, '-o', ...
    'Color', c1, 'MarkerEdgeColor', c1, 'MarkerFaceColor', c1, ...
    'LineWidth', 1.0, 'CapSize', 8, 'MarkerSize', 5);
hold on

yplot = [SODAsec_1e8(7:12), SODAsec_1e8(1:6)];
elow  = [SODAerr_low_1e8(7:12), SODAerr_low_1e8(1:6)];
ehigh = [SODAerr_high_1e8(7:12), SODAerr_high_1e8(1:6)];
errorbar(xplot, yplot, elow, ehigh, '-o', ...
    'Color', c2, 'MarkerEdgeColor', c2, 'MarkerFaceColor', c2, ...
    'LineWidth', 1.0, 'CapSize', 8, 'MarkerSize', 5);
hold on
yplot = [ORAS5sec_1e8(7:12), ORAS5sec_1e8(1:6)];
elow  = [ORAS5err_low_1e8(7:12), ORAS5err_low_1e8(1:6)];
ehigh = [ORAS5err_high_1e8(7:12), ORAS5err_high_1e8(1:6)];
errorbar(xplot, yplot, elow, ehigh, '-o', ...
    'Color', c3, 'MarkerEdgeColor', c3, 'MarkerFaceColor', c3, ...
    'LineWidth', 1.0, 'CapSize', 8, 'MarkerSize', 5);

yplot_mean1 = mean([[GODASsec_1e8(7:12), GODASsec_1e8(1:6)]; ...
                   [SODAsec_1e8(7:12), SODAsec_1e8(1:6)]; ...
                   [ORAS5sec_1e8(7:12), ORAS5sec_1e8(1:6)]], 1, 'omitnan');
elow_mean  = mean([[GODASerr_low_1e8(7:12), GODASerr_low_1e8(1:6)]; ...
                   [SODAerr_low_1e8(7:12), SODAerr_low_1e8(1:6)]; ...
                   [ORAS5err_low_1e8(7:12), ORAS5err_low_1e8(1:6)]], 1, 'omitnan');
ehigh_mean = mean([[GODASerr_high_1e8(7:12), GODASerr_high_1e8(1:6)]; ...
                   [SODAerr_high_1e8(7:12), SODAerr_high_1e8(1:6)]; ...
                   [ORAS5err_high_1e8(7:12), ORAS5err_high_1e8(1:6)]], 1, 'omitnan');
errorbar(xplot, yplot_mean1, elow_mean, ehigh_mean, '-o', ...
    'Color', 'k', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'k', ...
    'LineWidth', 2.4, 'CapSize', 10, 'MarkerSize', 5);

xlim([0.5 12.5]);
ylim([3 14]);
xticks(1:12);
xticklabels(month_label_full);
ylabel('10^{-8} s^{-1}', 'FontSize', fs_label);
legend('GODAS','SODA3.3.1','ORAS5','Mean','Location','northwest','Box','off');
set(gca,'FontSize',fs_axis,'TickDir','both');
title('(a) Atmospheric Thermal Damping Coefficient', ...
    'FontWeight','bold','FontSize',fs_main);
%figure2
ax2 = nexttile(2);
yplot = [GODAScouplingb(7:12), GODAScouplingb(1:6)];
ehigh  = -[GODAScouplingb(7:12) - GODAScouplingbint(7:12,1)', ...
         GODAScouplingb(1:6)  - GODAScouplingbint(1:6,1)'];
elow = -[GODAScouplingbint(7:12,2)' - GODAScouplingb(7:12), ...
         GODAScouplingbint(1:6,2)'  - GODAScouplingb(1:6)];
GODAScoupling_yplot = yplot;
GODAScoupling_elow = elow;
GODAScoupling_ehigh = ehigh;
errorbar(xplot, yplot, elow, ehigh, '-o', ...
    'Color', c1, 'MarkerEdgeColor', c1, 'MarkerFaceColor', c1, ...
    'LineWidth', 1.0, 'CapSize', 8, 'MarkerSize', 5);
hold on

yplot = [SODAcouplingb(7:12), SODAcouplingb(1:6)];
elow  = [SODAcouplingb(7:12) - SODAcouplingbint(7:12,1)', ...
         SODAcouplingb(1:6)  - SODAcouplingbint(1:6,1)'];
ehigh = [SODAcouplingbint(7:12,2)' - SODAcouplingb(7:12), ...
         SODAcouplingbint(1:6,2)'  - SODAcouplingb(1:6)];
SODAcoupling_yplot = yplot;
SODAcoupling_elow = elow;
SODAcoupling_ehigh = ehigh;
errorbar(xplot, yplot, elow, ehigh, '-o', ...
    'Color', c2, 'MarkerEdgeColor', c2, 'MarkerFaceColor', c2, ...
    'LineWidth', 1.0, 'CapSize', 8, 'MarkerSize', 5);
hold on
yplot = [ORAS5couplingb(7:12), ORAS5couplingb(1:6)];
elow  = -[ORAS5couplingbint(7:12,2)' - ORAS5couplingb(7:12), ...
         ORAS5couplingbint(1:6,2)'  - ORAS5couplingb(1:6)];
ehigh = -[ORAS5couplingb(7:12) - ORAS5couplingbint(7:12,1)', ...
         ORAS5couplingb(1:6)  - ORAS5couplingbint(1:6,1)'];
ORAS5coupling_yplot = yplot;
ORAS5coupling_elow = elow;
ORAS5coupling_ehigh = ehigh;
errorbar(xplot, yplot, elow, ehigh, '-o', ...
    'Color', c3, 'MarkerEdgeColor', c3, 'MarkerFaceColor', c3, ...
    'LineWidth', 1.0, 'CapSize', 8, 'MarkerSize', 5);
hold on
yplot_mean2 = mean([GODAScoupling_yplot; SODAcoupling_yplot; ORAS5coupling_yplot], 1, 'omitnan');
elow_mean = mean([GODAScoupling_elow; SODAcoupling_elow; ORAS5coupling_elow], 1, 'omitnan');
ehigh_mean = mean([GODAScoupling_ehigh; SODAcoupling_ehigh; ORAS5coupling_ehigh], 1, 'omitnan');
errorbar(xplot, yplot_mean2, elow_mean, ehigh_mean, '-o', ...
    'Color', 'k', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'k', ...
    'LineWidth', 2.4, 'CapSize', 10, 'MarkerSize', 5);

xlim([0.5 12.5]);
ylim([-2 20]);
yticks(0:4:20);
xticks(1:12);
xticklabels(month_label_full);
ylabel('10^{-3} N m^{-2} K^{-1}', 'FontSize', fs_label);
set(gca,'FontSize',fs_axis,'TickDir','both');
title('(b) Zonal wind stress-SST contrast Coupling strength', ...
    'FontWeight','bold','FontSize',fs_main);

ax3 = nexttile(3);
yplot = [GODAS_westbox_maxSSTcli(7:12), GODAS_westbox_maxSSTcli(1:6)];
plot(xplot, yplot, '-o', ...
    'Color', c1, 'MarkerEdgeColor', c1, 'MarkerFaceColor', c1, ...
    'LineWidth', 1, 'MarkerSize', 5);
hold on
yplot = [SODA_westbox_maxSSTcli(7:12), SODA_westbox_maxSSTcli(1:6)];
plot(xplot, yplot, '-o', ...
    'Color', c2, 'MarkerEdgeColor', c2, 'MarkerFaceColor', c2, ...
    'LineWidth', 1, 'MarkerSize', 5);
hold on
yplot = [ORAS5_westbox_maxSSTcli(7:12), ORAS5_westbox_maxSSTcli(1:6)];
plot(xplot, yplot, '-o', ...
    'Color', c3, 'MarkerEdgeColor', c3, 'MarkerFaceColor', c3, ...
    'LineWidth', 1, 'MarkerSize', 5);
hold on
yplot_mean3 = mean([[GODAS_westbox_maxSSTcli(7:12), GODAS_westbox_maxSSTcli(1:6)]; ...
                   [SODA_westbox_maxSSTcli(7:12), SODA_westbox_maxSSTcli(1:6)]; ...
                   [ORAS5_westbox_maxSSTcli(7:12), ORAS5_westbox_maxSSTcli(1:6)]], 1, 'omitnan');
plot(xplot, yplot_mean3, '-o', ...
    'Color', 'k', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'k', ...
    'LineWidth', 2.4, 'MarkerSize', 5);

xlim([0.5 12.5]);
xticks(1:12);
ylim([30 31]);
xticklabels(month_label_full);
ylabel('\circC', 'FontSize', fs_label);
set(gca,'FontSize',fs_axis,'TickDir','both');
title('(c) Western equatorial box maximum SST', ...
    'FontWeight','bold','FontSize',fs_main);
% 
%无量纲参数R的季节变化
R=yplot_mean3.*yplot_mean2./yplot_mean1;
Rmean=mean(yplot_mean3)*mean(yplot_mean2)/mean(yplot_mean1);
R=R/Rmean;
ax4 = nexttile(4);
plot(xplot, R, '-o', ...
    'Color', 'k', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'k', ...
    'LineWidth', 2.4, 'MarkerSize', 5);
xlim([0.5 12.5]);
xticks(1:12);
xticklabels(month_label_full);
ylabel('Nomalized R', 'FontSize', fs_label);
set(gca,'FontSize',fs_axis,'TickDir','both');
title('(d) Normalized Dimensionless Parameter R', ...
    'FontWeight','bold','FontSize',fs_main);
