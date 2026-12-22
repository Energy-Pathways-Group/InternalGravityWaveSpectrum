function paperFigures45(models)
% Regenerate the manuscript frequency and horizontal-wavenumber figures.
% With no argument, load or compute the three paper models. Passing the
% models from example.mlx also allows plotting a freshly assigned spectrum.
% The original GM reference formulas and plotting conventions are from
% NonHydrostaticInternalWaves/src/Paper_figures_fixed.mlx.

cacheDirectory = fullfile('data','paperFigures45_K2000km_100m_nK256_nJ128');
if ~isfolder(cacheDirectory), mkdir(cacheDirectory); end
spectraFile = fullfile(cacheDirectory,'spectra.mat');
if nargin == 0 && isfile(spectraFile)
    saved = load(spectraFile,'spectra','gm');
    spectra = saved.spectra;
    gm = saved.gm;
else
    if nargin == 0
        models = paperFigureModels();
    end
    assert(numel(models)==3 && all(~cellfun(@isempty,models)), ...
        'Supply the exponential, Northeast Pacific, and Agulhas models.');
    spectra = calculateSpectra(models);
    gm = gmReference(models{1});
    save(spectraFile,'spectra','gm','-v7.3')
    fprintf('Saved spectral data to %s.\n',spectraFile);
end

drawFigure(spectra,gm,'frequency',cacheDirectory)
drawFigure(spectra,gm,'horizontal',cacheDirectory)
end

function spectra = calculateSpectra(models)
    depths = [-300,-2000];
    components = {'HKE','VKE','PE'};
    stations = {'Exp','NE Pacific','Agu'};
    spectra = struct([]);
    for s = 1:numel(models)
        model = models{s};
        fprintf('Calculating spectra for %s.\n',stations{s});
        spectra(s).station = stations{s};
        spectra(s).depths = depths;
        spectra(s).Kcpm = model.KRadialLog/(2*pi);
        omega = model.omegaVector;
        spectra(s).frequencyCPD = omega*86400/(2*pi);
        spectra(s).Ncpd = sqrt(max(model.N2(depths),0))*86400/(2*pi);
        spectra(s).horizontal = zeros(numel(model.KRadialLog),numel(depths),3);
        spectra(s).frequency = zeros(numel(omega),numel(depths),3);
        for c = 1:numel(components)
            for d = 1:numel(depths)
                h = model.energyAtHorizontalWavenumber(depths(d),components{c});
                w = model.energyAtFrequencies(depths(d),components{c},omegaVector=omega);
                assert(all(isfinite(h)) && all(isfinite(w)), 'Spectrum contains nonfinite values.');
                spectra(s).horizontal(:,d,c) = h(:)*1e4*2*pi;
                spectra(s).frequency(:,d,c) = w(:)*1e4;
            end
        end
    end
end

function gm = gmReference(exponentialModel)
    b = 1300;
    N0 = 3*2*pi/3600;
    E0 = 3.7426;
    f = abs(exponentialModel.f0);
    N = sqrt(exponentialModel.N2(-300));

    % Canonical hydrostatic GM at 300 m, using the original paper reference.
    j = 1:128;
    modeShape = @(j) (j.^2+3^2).^(-5/4);
    weights = modeShape(j)/sum(modeShape(1:100000));
    c = b*N0./(pi*j);
    K = exponentialModel.KRadialLog(:);
    omegaWaveSquared = (K.*c).^2;
    omegaSquared = f^2+omegaWaveSquared;
    radialWeight = (2/pi)*f.*c./omegaSquared;
    modalWeight = radialWeight.*weights;
    localEnergy = E0/b*N/N0;
    gm.Kcpm = K/(2*pi);
    gm.horizontal = 1e4*2*pi*localEnergy*[ ...
        sum(modalWeight.*(1+f^2./omegaSquared),2), ...
        sum(modalWeight.*omegaWaveSquared,2)/N^2, ...
        sum(modalWeight.*omegaWaveSquared./omegaSquared,2)];

    omega = linspace(1.01*f,0.01,1000).';
    B = f./(omega.*sqrt(omega.^2-f^2));
    gm.frequencyCPD = omega*86400/(2*pi);
    % Preserve the reference scaling in the original withN frequency plot.
    gm.frequency = [1e-3*B.*(1+f^2./omega.^2), ...
        9e1*B.*(omega.^2-f^2), ...
        7e-4*B.*(1-f^2./omega.^2)];
end

function drawFigure(spectra,gm,domain,outputDirectory)
    colors = [0,0.4471,0.7412; 0.8510,0.3255,0.0980; 0.4941,0.1843,0.5569];
    lineWidths = [2.5,1];
    ylabels = {'$\langle u^2 + \upsilon^2 \rangle$', ...
        '$\langle w^2 \rangle$', '$\langle N^2 \eta^2 \rangle$'};
    if strcmp(domain,'frequency')
        xField = 'frequencyCPD';
        xLabel = 'Frequency [cpd]';
        units = ' [cm$^2$ s$^{-2}$]';
        xLimits = [1,110];
        xTicks = [1,10,100];
        yLimits = {[1e-8,1e2],[1e-4,2e-2],[5e-4,5.1]};
        yTicks = {10.^(-8:2:2),10.^(-4:-2),10.^(-3:0)};
        filename = 'FrequencySpectrum_allStations_NE_Pacific';
        % Saved frequency-bin energies use 1e4 SI-to-cm^2 conversion.
        % The published frequency figure used 1e3 for the plotted values.
        modelPlotScale = 0.1;
    else
        xField = 'Kcpm';
        xLabel = 'Horizontal wavenumber [cpm]';
        units = ' [cm$^2$ s$^{-2}$ cpm$^{-1}$]';
        xLimits = [5e-7,1e-2];
        xTicks = [1e-6,1e-4,1e-2];
        yLimits = {[1e-2,1e7],[1e-4,1e3],[1e-2,1e6]};
        yTicks = {[1e-2,1,1e2,1e4,1e6,1e7],[1e-4,1e-2,1,1e2,1e3],10.^(-2:2:6)};
        filename = 'Figure4-HorizontalSpec_NE_Pacific';
        modelPlotScale = 1;
    end

    fig = figure('Color','w','Units','centimeters','Position',[1,1,9,18], ...
        'Name',filename,'NumberTitle','off');
    layout = tiledlayout(fig,3,1,'TileSpacing','compact','Padding','compact');
    axesList = gobjects(3,1);
    legendHandles = gobjects(6,1);
    legendEntries = cell(6,1);
    for c = 1:3
        ax = nexttile(layout,c);
        axesList(c) = ax;
        hold(ax,'on')
        for s = 1:3
            for d = 1:2
                curve = loglog(ax,spectra(s).(xField),modelPlotScale*spectra(s).(domain)(:,d,c), ...
                    'Color',colors(s,:),'LineWidth',lineWidths(d));
                if c == 1
                    i = 2*(s-1)+d;
                    legendHandles(i) = curve;
                    legendEntries{i} = sprintf('%s %d m',spectra(s).station,abs(spectra(s).depths(d)));
                end
            end
        end
        loglog(ax,gm.(xField),gm.(domain)(:,c),'k--','LineWidth',1.5,'HandleVisibility','off');
        set(ax,'XScale','log','YScale','log','XLim',xLimits,'XTick',xTicks, ...
            'YLim',yLimits{c},'YTick',yTicks{c},'FontSize',11,'TickDir','out','Box','off', ...
            'XGrid','on','YGrid','on','XMinorGrid','on','YMinorGrid','on');
        ylabel(ax,[ylabels{c},units],'Interpreter','latex')
        if c < 3
            ax.XTickLabel = [];
        else
            xlabel(ax,xLabel)
        end

        if strcmp(domain,'frequency') && c == 2
            logLimits = log10(ax.YLim);
            markerBottom = 10^(logLimits(2)-0.12*diff(logLimits));
            markerTop = 10^(logLimits(2)-0.01*diff(logLimits));
            for s = 1:3
                for d = 1:2
                    plot(ax,spectra(s).Ncpd(d)*[1,1],[markerBottom,markerTop], ...
                        'Color',colors(s,:),'LineWidth',lineWidths(d),'HandleVisibility','off');
                end
            end
            text(ax,0.98,0.97,'$N(z)$','Units','normalized','Interpreter','latex', ...
                'HorizontalAlignment','right','VerticalAlignment','top', ...
                'FontSize',10,'BackgroundColor','w','Margin',1)
        elseif strcmp(domain,'horizontal') && c == 3
            kref = [2e-5,1e-3];
            for exponent = [-1,-1.5]
                yref = 50*(kref/kref(1)).^exponent;
                loglog(ax,kref,yref,'k-.','LineWidth',0.75,'HandleVisibility','off')
                if exponent == -1
                    labelHeight = 1.8*yref(2);
                else
                    labelHeight = 0.7*yref(2);
                end
                text(ax,1.15*kref(2),labelHeight,sprintf('k^{%g}',exponent), ...
                    'FontSize',10,'FontWeight','bold','VerticalAlignment','middle')
            end
        end
    end
    legend(axesList(1),legendHandles,legendEntries,'Location','southwest', ...
        'FontSize',8,'Box','off','AutoUpdate','off');
    exportgraphics(fig,fullfile(outputDirectory,[filename,'.png']),'Resolution',600)
    exportgraphics(fig,fullfile(outputDirectory,[filename,'.pdf']),'ContentType','vector')
    savefig(fig,fullfile(outputDirectory,[filename,'.fig']))
    fprintf('Saved %s.\n',filename);
end
