%% 温度文件
%读文件
clear;
clc;
lon  = ncread('potential_temperature.nc', 'lon');
lat  = ncread('potential_temperature.nc', 'lat');
lev  = ncread('potential_temperature.nc', 'lev');
temp = ncread('potential_temperature.nc', 'temp');
time = ncread('potential_temperature.nc', 'time');
%% SST
sst = temp(:, :, 1, :);
sst = reshape(sst, size(temp, 1), size(temp, 2), size(temp, 4));
missingValue = ncreadatt('potential_temperature.nc', 'temp', 'missing_value');
fillValue = ncreadatt('potential_temperature.nc', 'temp', '_FillValue');
sst(sst == missingValue | sst == fillValue) = NaN;
%% SST 气候态场
for i=1:340
    for j=1:120
        sstc(i,j)=mean(sst(i,j,:),'omitnan');
    end
end
% 绘制 
% m_contourf 要求温度场的维度顺序为 latitude x longitude。
temperatureLevels = 15:1:29;

% 将超出色标范围的有效温度截断至首尾颜色，同时保留 NaN。
sstPlot = sstc;

% 参考图配色：深蓝 -> 蓝 -> 浅蓝 -> 近白 -> 浅红 -> 红 -> 深红。
colorAnchors = [ ...
     32,  65, 140; ... % 深蓝
     70, 115, 190; ... % 蓝
    170, 195, 225; ... % 浅蓝
    245, 240, 238; ... % 近白
    250, 190, 185; ... % 浅红
    230,  75,  65; ... % 红
    150,  25,  35  ... % 深红
    ] / 255;
anchorPositions = linspace(1, numel(temperatureLevels), size(colorAnchors, 1));
sstColormap = interp1(anchorPositions, colorAnchors, ...
    1:numel(temperatureLevels), 'linear');

ClimatologyFigure = figure('Color', 'w', 'Position', [80 40 1400 950]);
ClimatologyLayout = tiledlayout(ClimatologyFigure, 2, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
sstMapAxes = nexttile(ClimatologyLayout, 1);
axes(sstMapAxes);
m_proj('miller', 'lon', [120 290], 'lat', [-30 30]);
m_contourf(lon, lat, sstPlot', temperatureLevels, 'LineStyle', 'none');
colormap(sstMapAxes, sstColormap);
caxis(sstMapAxes, [temperatureLevels(1), temperatureLevels(end)]);
hold on;

% 陆地和海岸线。
m_coast('patch', [0.7,0.7,0.7], 'edgecolor', [0.7,0.7,0.7]);

% 保留经纬度刻度和边框，但不绘制内部网格线。
m_grid('box', 'on', 'tickdir', 'out', 'linestyle', 'none', ...
     'xtick', 120:30:270, 'ytick', -30:10:30, ...
    'fontsize', 16, 'fontname', 'Times New Roman');

% 标出 120°E-155°W、5°S-5°N 的赤道太平洋区域。
regionLon = [120, 205, 205, 120, 120];
regionLat = [-5, -5, 5, 5, -5];
regionBox = m_line(regionLon, regionLat, ...
    'Color', [0.1, 0.8, 0.1], 'LineStyle', '-', 'LineWidth', 2);

% 标出 155°W-70°W、5°S-5°N 的东赤道太平洋区域。
eastRegionLon = [205, 290, 290, 205, 205];
eastRegionLat = [-5, -5, 5, 5, -5];
eastRegionBox = m_line(eastRegionLon, eastRegionLat, ...
    'Color', [0.1, 0.8, 0.1], 'LineStyle', '-', 'LineWidth', 2);
title(sstMapAxes, '(a) SST', 'FontName', 'Times New Roman', ...
    'FontSize', 18, 'FontWeight', 'bold');


%% 计算西赤道太平洋区域的最大 SST，参数te
teLonMask = lon >= 120 & lon <= 205;
teLatMask = lat >= -5 & lat <= 5;
teRegion = sstc(teLonMask, teLatMask);
[Te, teLinearIndex] = max(teRegion, [], 'all', 'omitnan');

% 将区域内的线性索引转换回实际经纬度。
[teLonSubIndex, teLatSubIndex] = ind2sub(size(teRegion), teLinearIndex);
teLonValues = lon(teLonMask);
teLatValues = lat(teLatMask);
TeLon = teLonValues(teLonSubIndex);
TeLat = teLatValues(teLatSubIndex);

% 用黄底黑边圆点标出最大 SST 的位置。
axes(sstMapAxes);
teMaxMarker = m_line(TeLon, TeLat, 'LineStyle', 'none', ...
    'Marker', 'o', 'MarkerSize', 9, 'MarkerEdgeColor', 'k', ...
    'MarkerFaceColor', 'y', 'LineWidth', 1.5);

sstCb = colorbar(sstMapAxes, 'eastoutside');
sstCb.Ticks = temperatureLevels;
sstCb.Label.String = '°C';
sstCb.Label.Interpreter = 'tex';
sstCb.FontName = 'Times New Roman';
sstCb.FontSize = 16;
%% 整个赤道太平洋SST年际异常
equatorialLatMask = lat >= -5 & lat <= 5;
EPsst=sst(:,equatorialLatMask,:);
for i=1:432
    EPsst1(i)=mean(EPsst(:,:,i),'all','omitnan');
end
for i=1:12
    EPssta(i:12:432)=EPsst1(i:12:432)-mean(EPsst1(i:12:432));
end
%% 纬向SST梯度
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
%% 赤道太平洋上层海洋温度
EPupperO = temp(:,51:70, 1:21, :);
% 绘制赤道太平洋上层海洋气候态温度剖面
EPupperOc=mean(EPupperO,4,'omitnan');
EPupperOcm=reshape(mean(EPupperOc,2,'omitnan'),340,21);
EPupperOcm=EPupperOcm';
assert(isequal(size(EPupperOcm), [21, numel(lon)]), ...
    'EPupperOcm 的维度必须为 depth x longitude。');

upperOceanLevels = temperatureLevels;
upperOceanDepth = lev(1:21);

% 将范围外的有效温度截断至色标端点，同时保留 NaN。
upperOceanPlot = EPupperOcm;
validUpperOcean = ~isnan(upperOceanPlot);
upperOceanPlot(validUpperOcean) = min(max(upperOceanPlot(validUpperOcean), upperOceanLevels(1)),upperOceanLevels(end));

upperOceanAxes = nexttile(ClimatologyLayout, 3);
contourf(upperOceanAxes, lon, upperOceanDepth, upperOceanPlot, ...
    upperOceanLevels, 'LineStyle', 'none');
colormap(upperOceanAxes, sstColormap);
caxis(upperOceanAxes, [upperOceanLevels(1), upperOceanLevels(end)]);

set(upperOceanAxes, 'YDir', 'reverse', ...
    'XLim', [120 290], 'YLim', [5 300], ...
    'XTick', [120 150 180 210 240 270], ...
    'XTickLabel', {'120°E', '150°E', '180°', '150°W', ...
                   '120°W', '90°W'}, ...
    'YTick', [5,50:50:300], 'TickDir', 'out', ...
    'FontName', 'Times New Roman', 'FontSize', 16, ...
    'LineWidth', 1, 'Box', 'on', 'Color', [0.7,0.7,0.7]);
grid(upperOceanAxes, 'off');
xlabel(upperOceanAxes, 'Longitude', ...
    'FontName', 'Times New Roman', 'FontSize', 16);
ylabel(upperOceanAxes, 'Depth (m)', ...
    'FontName', 'Times New Roman', 'FontSize', 16);
title(upperOceanAxes, '(c) Upper Ocean Temperature in Equatorial Pacific', ...
    'FontName', 'Times New Roman', 'FontSize', 18, ...
    'FontWeight', 'bold');

temperatureCb = colorbar(upperOceanAxes, 'eastoutside');
temperatureCb.Ticks = temperatureLevels;
temperatureCb.Label.String = '°C';
temperatureCb.Label.Interpreter = 'tex';
temperatureCb.FontName = 'Times New Roman';
temperatureCb.FontSize = 16;

% 取消M_Map设置的手动地理纵横比，使上下两个绘图区等宽等高。
axis(sstMapAxes, 'normal');
set(findall(ClimatologyFigure, '-property', 'FontName'), ...
    'FontName', 'Times New Roman');
% 逐经度线性插值计算20℃等温线深度（温跃层深度代理）。
D20 = NaN(1, numel(lon));
for i = 1:numel(lon)
    temperatureProfile = EPupperOcm(:, i);

    % 若某个原始深度层恰好为20℃，直接采用该层深度。
    exactLevel = find(isfinite(temperatureProfile) & ...
        temperatureProfile == 20, 1, 'first');
    if ~isempty(exactLevel)
        D20(i) = upperOceanDepth(exactLevel);
        continue;
    end

    % 否则采用从海表向下遇到的第一次20℃穿越。
    temperatureOffset = temperatureProfile - 20;
    crossingLevel = find(isfinite(temperatureOffset(1:end-1)) & ...
        isfinite(temperatureOffset(2:end)) & ...
        temperatureOffset(1:end-1) .* temperatureOffset(2:end) < 0, ...
        1, 'first');
    if ~isempty(crossingLevel)
        temperature1 = temperatureProfile(crossingLevel);
        temperature2 = temperatureProfile(crossingLevel + 1);
        depth1 = upperOceanDepth(crossingLevel);
        depth2 = upperOceanDepth(crossingLevel + 1);
        D20(i) = depth1 + (20 - temperature1) * ...
            (depth2 - depth1) / (temperature2 - temperature1);
    end
end

% 将20℃等温线深度
hold(upperOceanAxes, 'on');
D20Line = plot(upperOceanAxes, lon(:), D20(:), ...
    'k-', 'LineWidth', 2);
hold(upperOceanAxes, 'off');
% 120W处气候态温跃层深度
D20W120=mean(D20(240:241));

% 逐经度线性插值计算D20W120深度处的温度，并对东赤道太平洋所有经度求平均。
temperatureAtD20W120 = NaN(1, size(EPupperOcm, 2)/2, 'like', EPupperOcm);
for i = 171:size(EPupperOcm, 2)
    temperatureProfile = EPupperOcm(:, i);
    validProfile = isfinite(upperOceanDepth) & isfinite(temperatureProfile);
    if nnz(validProfile) >= 2
        temperatureAtD20W120(i) = interp1( ...
            upperOceanDepth(validProfile), temperatureProfile(validProfile), ...
            D20W120, 'linear');
    end
end
meanTemperatureAtD20W120 = mean(temperatureAtD20W120, 'omitnan');

% 纬向平均温跃层深度
D20zm=mean(D20,'omitnan');
%% 120W处气候态垂直温度廓线
W120profile=mean(EPupperOcm(:,240:241),2);
W120profileDepth = double(lev(1:21));

% 120W温度廓线双曲正切拟合
% 拟合范围：深度50–200 m
profileFitRange = [50, 200];

% 公式中的z向上为正，因此海洋内部z为负值
profileFitMask = ...
    W120profileDepth >= profileFitRange(1) & ...
    W120profileDepth <= profileFitRange(2) & ...
    isfinite(W120profile);

zFit = -W120profileDepth(profileFitMask);
temperatureFit = double(W120profile(profileFitMask));

% 已知参数
Te = 30.21;

% q = [Tb, z0, log(Hstar)]
% 使用log(Hstar)保证Hstar始终为正
decodeParameters = @(q) [q(1), q(2), exp(q(3))];

temperatureModel = @(p, z) ...
    Te - (Te - p(1))./2 .* ...
    (1 - tanh((z + p(2))./p(3)));

objectiveFunction = @(q) sum( ...
    (temperatureFit - ...
     temperatureModel(decodeParameters(q), zFit)).^2);

% 参考参数作为初值
initialParameters = [17.3, 75, 65];
q0 = [initialParameters(1), ...
      initialParameters(2), ...
      log(initialParameters(3))];

options = optimset( ...
    'Display', 'iter', ...
    'TolX', 1e-11, ...
    'TolFun', 1e-13, ...
    'MaxIter', 20000, ...
    'MaxFunEvals', 20000);

[qFit, SSE] = fminsearch(objectiveFunction, q0, options);

fittedParameters = decodeParameters(qFit);

Tb    = fittedParameters(1);
z0    = fittedParameters(2);
Hstar = fittedParameters(3);

% 拟合优度
temperaturePrediction = ...
    temperatureModel(fittedParameters, zFit);

residual = temperatureFit - temperaturePrediction;

RMSE = sqrt(mean(residual.^2));
R2 = 1 - sum(residual.^2) / ...
    sum((temperatureFit - mean(temperatureFit)).^2);

fprintf('\n拟合结果：\n');
fprintf('Tb    = %.6f degC\n', Tb);
fprintf('z0    = %.6f m\n', z0);
fprintf('Hstar = %.6f m\n', Hstar);
fprintf('SSE   = %.6f\n', SSE);
fprintf('RMSE  = %.6f degC\n', RMSE);
fprintf('R^2   = %.6f\n', R2);

depthForPlot = linspace(50, 200, 500)';
zForPlot = -depthForPlot;

temperatureForPlot = ...
    temperatureModel(fittedParameters, zForPlot);

W120ProfileAxes = nexttile(ClimatologyLayout, 2);

profileObservationLine = plot(W120ProfileAxes, ...
    W120profile, W120profileDepth, ...
    'ko-', 'LineWidth', 1.2, ...
    'MarkerFaceColor', 'k', ...
    'DisplayName', 'Observation');

hold(W120ProfileAxes, 'on');

profileFitLine = plot(W120ProfileAxes, ...
    temperatureForPlot, depthForPlot, ...
    'r-', 'LineWidth', 2.5, ...
    'DisplayName', 'Tanh fit');

hold(W120ProfileAxes, 'off');

set(W120ProfileAxes, ...
    'YDir', 'reverse', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 16, ...
    'LineWidth', 1, ...
    'Box', 'on');

ylim(W120ProfileAxes, [50, 200]);
xlabel(W120ProfileAxes, 'Temperature (°C)', ...
    'FontName', 'Times New Roman', 'FontSize', 16);
ylabel(W120ProfileAxes, 'Depth (m)', ...
    'FontName', 'Times New Roman', 'FontSize', 16);
legend(W120ProfileAxes, [profileObservationLine, profileFitLine], ...
    {'Observation', 'Tanh fit'}, 'Location', 'best');
grid(W120ProfileAxes, 'on');

title(W120ProfileAxes, { ...
    '(c) Temperature Profile at 120°W', }, ...
    'FontName', 'Times New Roman', 'FontSize', 18, ...
    'FontWeight', 'bold');
%% 计算东、西赤道太平洋温跃层深度年际异常的时间序列
tmissingValue = ncreadatt('potential_temperature.nc', 'temp', 'missing_value');
tfillValue = ncreadatt('potential_temperature.nc', 'temp', '_FillValue');
EPupperO(EPupperO == tmissingValue | EPupperO == tfillValue) = NaN;
EPupperOmeridionalmean=reshape(mean(EPupperO,2,'omitnan'),size(EPupperO,1),size(EPupperO,3),size(EPupperO,4));
WEPupperOmeridionalmean=EPupperOmeridionalmean(1:170,:,:);
EEPupperOmeridionalmean=EPupperOmeridionalmean(171:340,:,:);
upperOceanDepth = lev(1:21);
for i=1:432
    for j=1:170
        temperatureProfile = WEPupperOmeridionalmean(j,:,i);
        % 若某个原始深度层恰好为20℃，直接采用该层深度。
        exactLevel = find(isfinite(temperatureProfile) & ...
        temperatureProfile == 20, 1, 'first');
        if ~isempty(exactLevel)
            D20(j,i) = upperOceanDepth(exactLevel);
            continue;
        end
        % 否则采用从海表向下遇到的第一次20℃穿越。
        temperatureOffset = temperatureProfile - 20;
        crossingLevel = find(isfinite(temperatureOffset(1:end-1)) & ...
        isfinite(temperatureOffset(2:end)) & ...
        temperatureOffset(1:end-1) .* temperatureOffset(2:end) < 0, ...
        1, 'first');
        if ~isempty(crossingLevel)
            temperature1 = temperatureProfile(crossingLevel);
            temperature2 = temperatureProfile(crossingLevel + 1);
            depth1 = upperOceanDepth(crossingLevel);
            depth2 = upperOceanDepth(crossingLevel + 1);
            D20(j,i) = depth1 + (20 - temperature1) * ...
            (depth2 - depth1) / (temperature2 - temperature1);
        end
    end
    WEPD20(i)=mean(D20(:,i),'omitnan');
end
for i=1:432
    for j=1:170
        temperatureProfile = EEPupperOmeridionalmean(j,:,i);
        % 若某个原始深度层恰好为20℃，直接采用该层深度。
        exactLevel = find(isfinite(temperatureProfile) & ...
        temperatureProfile == 20, 1, 'first');
        if ~isempty(exactLevel)
            D20(j,i) = upperOceanDepth(exactLevel);
            continue;
        end
        % 否则采用从海表向下遇到的第一次20℃穿越。
        temperatureOffset = temperatureProfile - 20;
        crossingLevel = find(isfinite(temperatureOffset(1:end-1)) & ...
        isfinite(temperatureOffset(2:end)) & ...
        temperatureOffset(1:end-1) .* temperatureOffset(2:end) < 0, ...
        1, 'first');
        if ~isempty(crossingLevel)
            temperature1 = temperatureProfile(crossingLevel);
            temperature2 = temperatureProfile(crossingLevel + 1);
            depth1 = upperOceanDepth(crossingLevel);
            depth2 = upperOceanDepth(crossingLevel + 1);
            D20(j,i) = depth1 + (20 - temperature1) * ...
            (depth2 - depth1) / (temperature2 - temperature1);
        end
    end
    EEPD20(i)=mean(D20(:,i),'omitnan');
end
for i=1:12
    WEPD20a(i:12:432)=WEPD20(i:12:432)-mean(WEPD20(i:12:432));
    EEPD20a(i:12:432)=EEPD20(i:12:432)-mean(EEPD20(i:12:432));
end

% 纬向梯度
thermocdepthzonalcontrasta=WEPD20a-EEPD20a;

% 计算 WEPD20a 的 tendency（m yr^-1）。内部点采用中心差分，
% 首尾点采用单边差分，并使用实际的月间隔（28-31 天）。
assert(numel(time) == numel(WEPD20a), ...
    'time 与 WEPD20a 必须包含相同数量的时间点。');
timeYears = (double(time(:)) - double(time(1))) / 365.2425;
assert(all(diff(timeYears) > 0), 'time 必须严格递增。');

WEPD20aColumn = double(WEPD20a(:));
WEPD20aTendencyColumn = NaN(size(WEPD20aColumn));
WEPD20aTendencyColumn(1) = ...
    (WEPD20aColumn(2) - WEPD20aColumn(1)) / ...
    (timeYears(2) - timeYears(1));
WEPD20aTendencyColumn(2:end-1) = ...
    (WEPD20aColumn(3:end) - WEPD20aColumn(1:end-2)) ./ ...
    (timeYears(3:end) - timeYears(1:end-2));
WEPD20aTendencyColumn(end) = ...
    (WEPD20aColumn(end) - WEPD20aColumn(end-1)) / ...
    (timeYears(end) - timeYears(end-1));
WEPD20aTendencyColumn(isnan(WEPD20aColumn)) = NaN;
WEPD20aTendency = reshape(WEPD20aTendencyColumn, size(WEPD20a));
assert(isequal(size(WEPD20aTendency), size(WEPD20a)), ...
    'WEPD20aTendency 必须与 WEPD20a 具有相同尺寸。');
%% 计算参数r
X1 = [WEPD20a(2:431)', zonal_contrasta(2:431)'];
model1 = fitlm(X1, WEPD20aTendency(2:431), ...
    'VarNames', {'x1', 'x2', 'y'});
disp(model1);
regressioncoef1 = model1.Coefficients.Estimate;
fith1tend=regressioncoef1(2)*WEPD20a+regressioncoef1(3)*zonal_contrasta;
%相关系数
rCorrelationMatrix = corrcoef(WEPD20aTendency, fith1tend);
rCorrelationCoefficient = rCorrelationMatrix(1, 2);
%% 混合层深度文件
mlt = ncread('mixed_layer_depth.nc', 'mlt');
missingValue = ncreadatt('mixed_layer_depth.nc', 'mlt', 'missing_value');
fillValue = ncreadatt('mixed_layer_depth.nc', 'mlt', '_FillValue');
mlt(mlt == missingValue | mlt == fillValue) = NaN;
% 计算5S-5N经向平均的气候态混合层深度
for i=1:340
    for j=1:20
        mltc(i,j)=mean(mlt(i,j,:),3,'omitnan');
    end
end
for i=1:340
    mltc1(i)=mean(mltc(i,:),2,'omitnan');
end

% 将混合层深度叠加到赤道太平洋上层海洋温度剖面。
assert(numel(mltc1) == numel(lon), ...
    'mltc1与lon必须包含相同数量的经度点。');
hold(upperOceanAxes, 'on');
mixedLayerDepthLine = plot(upperOceanAxes, lon(:), mltc1(:), ...
    'k--', 'LineWidth', 2);
hold(upperOceanAxes, 'off');

% 赤道太平洋纬向平均混合层深度
mltc2=mean(mltc1,'omitnan');

% 计算赤道东太平洋混合层深度时间序列
for k=1:432
    EEPmlt(k)=mean(mlt(171:340,:,k),'all','omitnan');
end

%% 海表净热通量文件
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
%% 计算参数c
cPredictor = -EPssta(:);
cResponse = EPnha(:);

cCorrelationMatrix = corrcoef(cPredictor, cResponse);
cCorrelationCoefficient = cCorrelationMatrix(1, 2);

cRegressionDenominator = sum(cPredictor .^ 2);
cRegressionCoefficient = sum(cPredictor .* cResponse) / ...
    cRegressionDenominator;
%% 赤道中太平洋纬向风应力文件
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
%% 计算α
%相关系数
alfaCorrelationMatrix = corrcoef(zonal_contrasta, CEP_zwsa);
alfaCorrelationCoefficient = alfaCorrelationMatrix(1, 2);
%回归系数
alfaRegressionDenominator = sum(zonal_contrasta .^ 2);
alfaRegressionCoefficient = sum(zonal_contrasta .* CEP_zwsa) / ...
    alfaRegressionDenominator;
%% 计算Sverdrup平衡系数
%相关系数
SBCorrelationMatrix = corrcoef(CEP_zwsa, thermocdepthzonalcontrasta);
SBCorrelationCoefficient = SBCorrelationMatrix(1, 2);
%回归系数
SBRegressionDenominator = sum(CEP_zwsa' .^ 2);
SBRegressionCoefficient = sum(CEP_zwsa' .* thermocdepthzonalcontrasta) / ...
    SBRegressionDenominator;
%% Nino3区纬向风应力文件
nino3_zwslon  = ncread('nino3_zonal_wind_stress.nc', 'lon');
nino3_zwslat  = ncread('nino3_zonal_wind_stress.nc', 'lat');
nino3_zws = ncread('nino3_zonal_wind_stress.nc', 'taux');
nino3_zwsmissingValue = ncreadatt('nino3_zonal_wind_stress.nc', 'taux', 'missing_value');
nino3_zwsfillValue = ncreadatt('nino3_zonal_wind_stress.nc', 'taux', '_FillValue');
nino3_zws(nino3_zws == nino3_zwsmissingValue | nino3_zws == nino3_zwsfillValue) = NaN;
for i=1:432
    nino3_zwsm(i)=mean(nino3_zws(:,:,i),'all','omitnan');
end
% 取反方向
nino3_zwsmreverse=-nino3_zwsm;
for i=1:12
    nino3_zwsa(i:12:432)=nino3_zwsmreverse(i:12:432)-mean(nino3_zwsmreverse(i:12:432));
end
%% 垂直速度文件
wlat=ncread('vertical_velocity.nc','lat');
wlon=ncread('vertical_velocity.nc','lon');
wlev=ncread('vertical_velocity.nc','lev');
wtime=ncread('vertical_velocity.nc','time');
w=ncread('vertical_velocity.nc','wt');
wmissingValue = ncreadatt('vertical_velocity.nc', 'wt', 'missing_value');
wfillValue = ncreadatt('vertical_velocity.nc', 'wt', '_FillValue');
w(w == wmissingValue | w == wfillValue) = NaN;
w47 = NaN(size(w, 1), size(w, 2), size(w, 4), 'like', w);
for k=1:size(w,4)
    for i=1:size(w,1)
        for j=1:size(w,2)
            wverticalprofile=w(i,j,:,k);
            w47(i,j,k) = interp1(wlev, squeeze(wverticalprofile), ...
                75, 'linear');
        end
    end
    EEPw47(k)=mean(w47(:,:,k),'all','omitnan');
end
for i=1:12
    EEPw47a(i:12:432)=EEPw47(i:12:432)-mean(EEPw47(i:12:432));
end
%混合层底部垂直速度气候态
EEPw47m=mean(EEPw47);
%% 赤道东太平洋上层海洋垂直速度气候态分布
% 依次对时间和纬度取平均，并整理为 depth x longitude。
wTimeMean = mean(w, 4, 'omitnan');
EEPwClimatology = reshape( ...
    mean(wTimeMean, 2, 'omitnan'), numel(wlon), numel(wlev))';
clear wTimeMean

assert(isequal(size(EEPwClimatology), [numel(wlev), numel(wlon)]), ...
    '垂直速度气候态的维度必须为 depth x longitude。');
validEEPwClimatology = EEPwClimatology(isfinite(EEPwClimatology));
assert(~isempty(validEEPwClimatology), '垂直速度气候态中不存在有效值。');

% 以 10^{-5} m s^{-1} 为单位绘图，并使用关于零对称的色阶。
EEPwClimatologyScaled = 1e5 .* EEPwClimatology;
EEPwLevels = -1.1:0.1:1.1;
EEPwColorAnchors = [ ...
     32,  65, 140; ...
     70, 115, 190; ...
    170, 195, 225; ...
    245, 240, 238; ...
    250, 190, 185; ...
    230,  75,  65; ...
    150,  25,  35  ...
    ] / 255;
EEPwAnchorPositions = linspace(1, numel(EEPwLevels), ...
    size(EEPwColorAnchors, 1));
EEPwColormap = interp1(EEPwAnchorPositions, EEPwColorAnchors, ...
    1:numel(EEPwLevels), 'linear');

EEPwClimatologyFigure = figure('Color', 'w', ...
    'Position', [100 80 1050 650]);
EEPwClimatologyAxes = axes(EEPwClimatologyFigure);
contourf(EEPwClimatologyAxes, wlon, wlev, EEPwClimatologyScaled, ...
    EEPwLevels, 'LineStyle', 'none');
colormap(EEPwClimatologyAxes, EEPwColormap);
clim(EEPwClimatologyAxes, [EEPwLevels(1), EEPwLevels(end)]);
hold(EEPwClimatologyAxes, 'on');
contour(EEPwClimatologyAxes, wlon, wlev, EEPwClimatologyScaled, ...
    [0 0], 'k-', 'LineWidth', 1);
hold(EEPwClimatologyAxes, 'off');

set(EEPwClimatologyAxes, 'YDir', 'reverse', ...
    'XLim', [min(wlon), max(wlon)], ...
    'YLim', [min(wlev), max(wlev)], ...
    'XTick', [-150, -120, -90], ...
    'XTickLabel', {'150°W', '120°W', '90°W'}, ...
    'YTick', [5, 50, 100, 150, 180], ...
    'TickDir', 'out', 'FontName', 'Times New Roman', ...
    'FontSize', 16, 'LineWidth', 1, 'Box', 'on', ...
    'Color', [0.7, 0.7, 0.7]);
grid(EEPwClimatologyAxes, 'off');
xlabel(EEPwClimatologyAxes, 'Longitude', ...
    'FontName', 'Times New Roman', 'FontSize', 16);
ylabel(EEPwClimatologyAxes, 'Depth (m)', ...
    'FontName', 'Times New Roman', 'FontSize', 16);
title(EEPwClimatologyAxes, ...
    'Climatological Vertical Velocity in Equatorial Eastern Pacific', ...
    'FontName', 'Times New Roman', 'FontSize', 18, ...
    'FontWeight', 'bold');

EEPwCb = colorbar(EEPwClimatologyAxes, 'eastoutside');
EEPwCb.Ticks = -1:0.5:1;
EEPwCb.Label.String = '10^{-5} m s^{-1}';
EEPwCb.Label.Interpreter = 'tex';
EEPwCb.FontName = 'Times New Roman';
EEPwCb.FontSize = 16;

%% 计算1/a
EEPw47a=EEPw47a(:);
CEP_zwsa=CEP_zwsa(:);
nino3_zwsa=nino3_zwsa(:);
WEPD20a=WEPD20a(:);
X = [CEP_zwsa, nino3_zwsa, WEPD20a];
model = fitlm(X, EEPw47a, ...
    'VarNames', {'x1', 'x2', 'x3', 'y'});
disp(model);
regressioncoef = model.Coefficients.Estimate;
fitw=regressioncoef(2)*CEP_zwsa+regressioncoef(3)*nino3_zwsa+regressioncoef(4)*WEPD20a;
%相关系数
aCorrelationMatrix = corrcoef(EEPw47a, fitw);
aCorrelationCoefficient = aCorrelationMatrix(1, 2);
%% 纬向洋流速度文件
ulat=ncread('zonal_velocity.nc','lat');
ulon=ncread('zonal_velocity.nc','lon');
ulev=ncread('zonal_velocity.nc','lev');
utime=ncread('zonal_velocity.nc','time');
u=ncread('zonal_velocity.nc','u');
umissingValue = ncreadatt('zonal_velocity.nc', 'u', 'missing_value');
ufillValue = ncreadatt('zonal_velocity.nc', 'u', '_FillValue');
u(u == umissingValue | u == ufillValue) = NaN;
for i=1:432
    u155W(i)=mean(u(2:3,:,:,i),'all','omitnan');
end
u155Wc=mean(u155W);
%% 计算参数S
%气候态平均
s=-u155Wc*mltc2/EEPw47m/8.67/10^6;
%% 赤道太平洋上层海洋纬向速度气候态分布
equatorialULon = ncread('u_equatorial_pacific.nc', 'longitude');
equatorialULat = ncread('u_equatorial_pacific.nc', 'latitude');
equatorialUDepth = ncread('u_equatorial_pacific.nc', 'depth');
equatorialUTime = ncread('u_equatorial_pacific.nc', 'time');
equatorialU = ncread('u_equatorial_pacific.nc', 'u');
equatorialUMissingValue = ncreadatt( ...
    'u_equatorial_pacific.nc', 'u', 'missing_value');
equatorialU(equatorialU == equatorialUMissingValue) = NaN;

assert(isequal(size(equatorialU), [337, 19, 21, 432]), ...
    'u_equatorial_pacific.nc中的u维度必须为337 x 19 x 21 x 432。');
assert(numel(equatorialUTime) == size(equatorialU, 4), ...
    '纬向速度时间坐标与u的第4维长度必须一致。');
assert(all(diff(double(equatorialULon)) > 0) && ...
    all(diff(double(equatorialULat)) > 0) && ...
    all(diff(double(equatorialUDepth)) > 0), ...
    '纬向速度的经度、纬度和深度坐标必须严格递增。');

% 先对时间、再对赤道带全部纬度求平均，输出为depth x longitude。
equatorialUTimeMean = mean(equatorialU, 4, 'omitnan');
equatorialUClimatology = reshape( ...
    mean(equatorialUTimeMean, 2, 'omitnan'), ...
    numel(equatorialULon), numel(equatorialUDepth))';
clear equatorialU equatorialUTimeMean

assert(isequal(size(equatorialUClimatology), [21, 337]), ...
    '纬向速度气候态的维度必须为21 x 337（depth x longitude）。');
validEquatorialU = equatorialUClimatology( ...
    isfinite(equatorialUClimatology));
assert(~isempty(validEquatorialU), '纬向速度气候态中不存在有效值。');

equatorialULevels = -0.25:0.025:0.25;
equatorialUAnchorPositions = linspace(1, numel(equatorialULevels), ...
    size(colorAnchors, 1));
equatorialUColormap = interp1(equatorialUAnchorPositions, ...
    colorAnchors, 1:numel(equatorialULevels), 'linear');

equatorialUAxes = nexttile(ClimatologyLayout, 4);
contourf(equatorialUAxes, equatorialULon, equatorialUDepth, ...
    equatorialUClimatology, equatorialULevels, 'LineStyle', 'none');
colormap(equatorialUAxes, equatorialUColormap);
caxis(equatorialUAxes, [equatorialULevels(1), equatorialULevels(end)]);
hold(equatorialUAxes, 'on');
hold(equatorialUAxes, 'off');

set(equatorialUAxes, 'YDir', 'reverse', ...
    'XLim', [120, 288.25], 'YLim', [5, 300], ...
    'XTick', [120, 150, 180, 210, 240, 270], ...
    'XTickLabel', {'120°E', '150°E', '180°', '150°W', ...
                   '120°W', '90°W'}, ...
    'YTick', [5, 50:50:300], 'TickDir', 'out', ...
    'FontName', 'Times New Roman', 'FontSize', 16, ...
    'LineWidth', 1, 'Box', 'on', 'Color', [0.7, 0.7, 0.7]);
grid(equatorialUAxes, 'off');
xlabel(equatorialUAxes, 'Longitude', ...
    'FontName', 'Times New Roman', 'FontSize', 16);
ylabel(equatorialUAxes, 'Depth (m)', ...
    'FontName', 'Times New Roman', 'FontSize', 16);
title(equatorialUAxes, '(d) Zonal Velocity in Equatorial Pacific', ...
    'FontName', 'Times New Roman', 'FontSize', 18, ...
    'FontWeight', 'bold');

equatorialUCb = colorbar(equatorialUAxes, 'eastoutside');
equatorialUCb.Ticks = -0.2:0.1:0.2;
equatorialUCb.Label.String = 'm s^{-1}';
equatorialUCb.Label.Interpreter = 'tex';
equatorialUCb.FontName = 'Times New Roman';
equatorialUCb.FontSize = 16;

% 统一图中所有文字的字体。
set(findall(ClimatologyFigure, '-property', 'FontName'), ...
    'FontName', 'Times New Roman');
%% 4个线性回归系数的绘图代码
Figure = figure('Color', 'w', 'Position', [80 40 1500 1000]);
Layout = tiledlayout(Figure, 4, 6, ...
    'TileSpacing', 'tight', 'Padding', 'compact');

leftAxes = gobjects(4, 1);
rightAxes = gobjects(4, 1);
panelLabels = {'(a)', '(b)', '(c)', '(d)'};

for rowIndex = 1:4
    firstTile = (rowIndex - 1) * 6 + 1;
    leftAxes(rowIndex) = nexttile(Layout, firstTile, [1 5]);
    rightAxes(rowIndex) = nexttile(Layout, firstTile + 5);

    set([leftAxes(rowIndex), rightAxes(rowIndex)], ...
        'FontName', 'Times New Roman', 'FontSize', 16, ...
        'LineWidth', 1, 'Box', 'on');

end
% 参数c
cPlotTime = datetime(1, 1, 1) + days(time(:));
cFittedSeries = cRegressionCoefficient .* (-EPssta(:));
cObservedLine = plot(leftAxes(1), cPlotTime, EPnha(:), ...
    'k-', 'LineWidth', 1.5);
hold(leftAxes(1), 'on');
cRegressionLine = plot(leftAxes(1), cPlotTime, cFittedSeries, ...
    'r-', 'LineWidth', 1.5);
hold(leftAxes(1), 'off');
cYearTicks = datetime(1980:5:2015, 1, 17);
xlim(leftAxes(1), [cPlotTime(1), cPlotTime(end)]);
ylim(leftAxes(1),[-40,40]);
xticks(leftAxes(1), cYearTicks);
xticklabels(leftAxes(1), []);
ylabel(leftAxes(1), 'W m^{-2}', ...
    'Interpreter', 'tex');
cLegend = legend(leftAxes(1), [cObservedLine, cRegressionLine], ...
    {'Q_{a}', '-ρC_{p}H_{1}cSST_{a}'}, ...
    'Location', 'northeast', 'Interpreter', 'tex','Box','off');

cTitle = title(leftAxes(1), ...
    '(a) Parameter c: Atmosphere Thermal Damping Rate', ...
    'FontName', 'Times New Roman', 'FontSize', 14, ...
    'FontWeight', 'bold');
set(cTitle, 'Units', 'normalized', 'Position', [0, 1.02, 0], ...
    'HorizontalAlignment', 'left');

seawaterSpecificHeatCapacity = 4000;  % J kg^{-1} K^{-1}
seawaterDensity = 1025;               % kg m^{-3}
cThermalDampingRate = cRegressionCoefficient / ...
    (seawaterSpecificHeatCapacity * seawaterDensity * mltc2);
cValueText = text(leftAxes(1), 0.97, 0.08, ...
    sprintf('c = %.2e ', cThermalDampingRate), ...
    'Units', 'normalized', 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', 'FontName', 'Times New Roman', ...
    'FontSize', 14, 'Interpreter', 'tex');

% 参数c的散点回归图
cScatter = scatter(rightAxes(1), cPredictor, cResponse, ...
    12, [0.35 0.35 0.35], 'filled', ...
    'MarkerFaceAlpha', 0.65, 'MarkerEdgeColor', 'none');
hold(rightAxes(1), 'on');
cScatterFitX = linspace(min(cPredictor), ...
    max(cPredictor), 200);
cScatterRegressionLine = plot(rightAxes(1), cScatterFitX, ...
    cRegressionCoefficient .* cScatterFitX, ...
    'k-', 'LineWidth', 1.5);
hold(rightAxes(1), 'off');

xlabel(rightAxes(1), '-SST_{a} (°C)', 'Interpreter', 'tex');
ylabel(rightAxes(1), 'Q_{a} W m^{-2}', 'Interpreter', 'tex');
set(rightAxes(1), 'YAxisLocation', 'right');
cCorrelationText = text(rightAxes(1), 0.05, 0.93, ...
    sprintf('R = %.2f', cCorrelationCoefficient), ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', 'FontName', 'Times New Roman', ...
    'FontSize', 14, 'Interpreter', 'tex');
ylim(rightAxes(1),[-40,40]);

% 参数α_couplingstrength
alfaPlotTime = cPlotTime;
zwsObservedLine = plot(leftAxes(2), alfaPlotTime, CEP_zwsa, ...
    'k-', 'LineWidth', 1.5);
hold(leftAxes(2), 'on');
zwsRegressionLine = plot(leftAxes(2), alfaPlotTime, alfaRegressionCoefficient*zonal_contrasta, ...
    'r-', 'LineWidth', 1.5);
hold(leftAxes(1), 'off');
alfaYearTicks = cYearTicks;
xticks(leftAxes(2), alfaYearTicks);
xticklabels(leftAxes(2), []);
alfaTitle = title(leftAxes(2), ...
    '(b) Parameter α: Dynamical Ocean-atmosphere Coupling Strength', ...
    'FontName', 'Times New Roman', 'FontSize', 14, ...
    'FontWeight', 'bold');
set(alfaTitle, 'Units', 'normalized', 'Position', [0, 1.02, 0], ...
    'HorizontalAlignment', 'left');
ylabel(leftAxes(2), 'N m^{-2}', ...
    'Interpreter', 'tex');
alfaLegend = legend(leftAxes(2), [zwsObservedLine, zwsRegressionLine], ...
    {'-τx_{a}', 'α(T1-T2)_{a}'}, ...
    'Location', 'northeast', 'Interpreter', 'tex','Box','off');
alfaValueText = text(leftAxes(2), 0.97, 0.08, ...
    sprintf('α = %.2e ', alfaRegressionCoefficient), ...
    'Units', 'normalized', 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', 'FontName', 'Times New Roman', ...
    'FontSize', 14, 'Interpreter', 'tex');
ylim(leftAxes(2),[-0.06,0.06]);

% 参数α的散点回归图
alfaScatter = scatter(rightAxes(2), zonal_contrasta, CEP_zwsa, ...
    12, [0.35 0.35 0.35], 'filled', ...
    'MarkerFaceAlpha', 0.65, 'MarkerEdgeColor', 'none');
hold(rightAxes(2), 'on');
alfaScatterFitX = linspace(min(zonal_contrasta), ...
    max(zonal_contrasta), 200);
alfaScatterRegressionLine = plot(rightAxes(2), alfaScatterFitX, ...
    alfaRegressionCoefficient .* alfaScatterFitX, ...
    'k-', 'LineWidth', 1.5);
hold(rightAxes(2), 'off');

xlabel(rightAxes(2), '(T1-T2)_{a} K', 'Interpreter', 'tex');
ylabel(rightAxes(2), '-τx_{a} N m^{-2}', 'Interpreter', 'tex');
set(rightAxes(2), 'YAxisLocation', 'right');
cCorrelationText = text(rightAxes(2), 0.05, 0.93, ...
    sprintf('R = %.2f', alfaCorrelationCoefficient), ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', 'FontName', 'Times New Roman', ...
    'FontSize', 14, 'Interpreter', 'tex');
ylim(rightAxes(2),[-0.06,0.06]);

% 参数1/a
aPlotTime = cPlotTime;
wObservedLine = plot(leftAxes(3), aPlotTime, EEPw47a, ...
    'k-', 'LineWidth', 1.5);
hold(leftAxes(3), 'on');
wRegressionLine = plot(leftAxes(3), aPlotTime, fitw, ...
    'r-', 'LineWidth', 1.5);
aYearTicks = cYearTicks;
xticks(leftAxes(3), aYearTicks);
xticklabels(leftAxes(3), []);
ylim(leftAxes(3),[-5e-6,5e-6]);
ylabel(leftAxes(3), '10^{-5} m/s', ...
    'Interpreter', 'tex');
yticklabels(leftAxes(3), [-0.5,0,0.5]);
aTitle = title(leftAxes(3), ...
    '(c) Parameter 1/a: Adjustment Timescale of Upwelling to Zonal Winds', ...
    'FontName', 'Times New Roman', 'FontSize', 14, ...
    'FontWeight', 'bold');
set(aTitle, 'Units', 'normalized', 'Position', [0, 1.02, 0], ...
    'HorizontalAlignment', 'left');
aLegend = legend(leftAxes(3), [wObservedLine, wRegressionLine], ...
    {'w_{a}', 'Fit w_{a}'}, ...
    'Location', 'northeast', 'Interpreter', 'tex','Box','off');
aValueText = text(leftAxes(3), 0.97, 0.08, ...
    sprintf('1/a = %.2e, A=%.2e, B=%.2e', 1e5*regressioncoef(2),1e5*regressioncoef(3),1e5*regressioncoef(4)), ...
    'Units', 'normalized', 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', 'FontName', 'Times New Roman', ...
    'FontSize', 14, 'Interpreter', 'tex');

% 参数1/a的散点回归图
mdl = fitlm(fitw, EEPw47a);
b = mdl.Coefficients.Estimate;

aScatter = scatter(rightAxes(3), fitw, EEPw47a, ...
    12, [0.35 0.35 0.35], 'filled', ...
    'MarkerFaceAlpha', 0.65, 'MarkerEdgeColor', 'none');
hold(rightAxes(3), 'on');
aScatterFitX = linspace(min(fitw), ...
    max(fitw), 200);
aScatterRegressionLine = plot(rightAxes(3), aScatterFitX, ...
    b(2) .* aScatterFitX, ...
    'k-', 'LineWidth', 1.5);
hold(rightAxes(3), 'off');

xlabel(rightAxes(3), '-1/a*τx_{a}-A*τxn3_{a}+B*h1_{a} 10^{-5}m/s', 'Interpreter', 'tex');
ylabel(rightAxes(3), 'w_{a} 10^{-5}m/s', 'Interpreter', 'tex');
set(rightAxes(3), 'YAxisLocation', 'right');
aCorrelationText = text(rightAxes(3), 0.05, 0.93, ...
    sprintf('R = %.2f', aCorrelationCoefficient), ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', 'FontName', 'Times New Roman', ...
    'FontSize', 14, 'Interpreter', 'tex');
ylim(rightAxes(3),[-5e-6,5e-6]);
xlim(rightAxes(3),[-5e-6,5e-6]);
yticklabels(rightAxes(3), [-0.5,0,0.5]);
xticklabels(rightAxes(3), [-0.5,0,0.5]);

% Sverdrup平衡系数
SBPlotTime = cPlotTime;
SBFittedSeries = SBRegressionCoefficient .* CEP_zwsa;
SBObservedLine = plot(leftAxes(4), SBPlotTime, thermocdepthzonalcontrasta, ...
    'k-', 'LineWidth', 1.5);
hold(leftAxes(4), 'on');
SBRegressionLine = plot(leftAxes(4), SBPlotTime, SBFittedSeries, ...
    'r-', 'LineWidth', 1.5);
hold(leftAxes(4), 'off');

SBYearTicks = cYearTicks;
xlim(leftAxes(4), [SBPlotTime(1), SBPlotTime(end)]);
ylim(leftAxes(4),[-75,75]);
xticks(leftAxes(4), SBYearTicks);
xticklabels(leftAxes(4), []);
yticks(leftAxes(4), [-75:25:75]);
ylabel(leftAxes(4), 'm', ...
    'Interpreter', 'tex');
SBLegend = legend(leftAxes(4), [SBObservedLine, SBRegressionLine], ...
    {'h1_{a}-h2_{a}', '-C_{sv}*τx_{a}'}, ...
    'Location', 'northeast', 'Interpreter', 'tex','Box','off');
SBTitle = title(leftAxes(4), ...
    '(d) Parameter C_{sv}: Sverdrup Balance Coefficient', ...
    'FontName', 'Times New Roman', 'FontSize', 14, ...
    'FontWeight', 'bold');
set(SBTitle, 'Units', 'normalized', 'Position', [0, 1.02, 0], ...
    'HorizontalAlignment', 'left');
SBValueText = text(leftAxes(4), 0.97, 0.08, ...
    sprintf('C_{sv} = %.2e ', SBRegressionCoefficient), ...
    'Units', 'normalized', 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', 'FontName', 'Times New Roman', ...
    'FontSize', 14, 'Interpreter', 'tex');

% Sverdrup平衡系数散点回归图
SBScatter = scatter(rightAxes(4), CEP_zwsa, thermocdepthzonalcontrasta, ...
    12, [0.35 0.35 0.35], 'filled', ...
    'MarkerFaceAlpha', 0.65, 'MarkerEdgeColor', 'none');
hold(rightAxes(4), 'on');
SBScatterFitX = linspace(min(CEP_zwsa), ...
    max(CEP_zwsa), 200);
SBScatterRegressionLine = plot(rightAxes(4), SBScatterFitX, ...
    SBRegressionCoefficient .* SBScatterFitX, ...
    'k-', 'LineWidth', 1.5);
hold(rightAxes(4), 'off');

xlabel(rightAxes(4), '-τx_{a}', 'Interpreter', 'tex');
ylabel(rightAxes(4), 'h1_{a}-h2_{a} m', 'Interpreter', 'tex');
set(rightAxes(4), 'YAxisLocation', 'right');
SBCorrelationText = text(rightAxes(4), 0.05, 0.93, ...
    sprintf('R = %.2f', SBCorrelationCoefficient), ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', 'FontName', 'Times New Roman', ...
    'FontSize', 14, 'Interpreter', 'tex');
ylim(rightAxes(4),[-75,75]);
xlim(rightAxes(4),[-0.06,0.06]);

% 参数r
% rPlotTime = cPlotTime;
% rObservedLine = plot(leftAxes(5), rPlotTime, WEPD20aTendency, ...
%     'k-', 'LineWidth', 1.5);
% hold(leftAxes(5), 'on');
% rRegressionLine = plot(leftAxes(5), rPlotTime, fith1tend, ...
%     'r-', 'LineWidth', 1.5);
% hold(leftAxes(4), 'off');
% 
% rYearTicks = cYearTicks;
% xlim(leftAxes(5), [rPlotTime(1), rPlotTime(end)]);
% ylim(leftAxes(5),[-100,100]);
% xticks(leftAxes(5), rYearTicks);
% xticklabels(leftAxes(5), [1980:5:2015]);
% yticks(leftAxes(5), [-100:50:100]);
% ylabel(leftAxes(5), 'm year^{-1}', ...
%     'Interpreter', 'tex');
% rLegend = legend(leftAxes(5), [rObservedLine, rRegressionLine], ...
%     {'dh1_{a}/dt', 'fit dh1_{a}/dt'}, ...
%     'Location', 'northeast', 'Interpreter', 'tex','Box','off');
% rTitle = title(leftAxes(5), ...
%     '(e) Parameter r: Ocean Adjustment Rate', ...
%     'FontName', 'Times New Roman', 'FontSize', 14, ...
%     'FontWeight', 'bold');
% set(rTitle, 'Units', 'normalized', 'Position', [0, 1.02, 0], ...
%     'HorizontalAlignment', 'left');
% rValueText = text(leftAxes(5), 0.97, 0.08, ...
%     sprintf('r = %.2e ', -regressioncoef1(2)), ...
%     'Units', 'normalized', 'HorizontalAlignment', 'right', ...
%     'VerticalAlignment', 'bottom', 'FontName', 'Times New Roman', ...
%     'FontSize', 14, 'Interpreter', 'tex');

for rowIndex = 1:4
   set([leftAxes(rowIndex), rightAxes(rowIndex)], ...
        'FontName', 'Times New Roman', 'FontSize', 12, ...
        'LineWidth', 1, 'Box', 'on');
end
