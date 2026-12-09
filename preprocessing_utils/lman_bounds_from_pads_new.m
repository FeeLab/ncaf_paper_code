function lmanBounds = lman_bounds_from_pads_new(padSignal, trigDelay, file_path, np_fs, activeShank, plotAx)

    % Get burstiness ratio
    [S, nMot, nPad] = size(padSignal);
    msS = np_fs / 1000;
    shortWin = [0.5 4]*msS; longWin = [10 30]*msS;
    ex0 = round((trigDelay-.06)*np_fs) - longWin(2);
    ex1 = round((trigDelay+.04)*np_fs);
    G = S + 2*longWin(2);
    burstIdx = nan(1, nPad);
    minRate = 3; % crossings per s of song required
    songDur = nMot*S/np_fs; % total aligned song time (s)

    for p = 1:nPad
        [s, m] = find(padSignal(:,:,p));
        if numel(s) < 200 || numel(s)/songDur < minRate, continue; end
        keep = s < ex0 | s >= ex1;
        s = s(keep); m = m(keep);
       
        k = (m-1)*G + s;

        n = @(x) discretize(x, [-Inf; k; Inf]) - 1;

        NShort = sum(n(k+shortWin(2)) - n(k+shortWin(1)));
        NLong = sum(n(k+longWin(2)) - n(k+longWin(1)));

        burstIdx(p) = (NShort / NLong) / (diff(shortWin) / diff(longWin));

    end

    padMod = burstIdx;

    thresh = 1.3;

    file_name = name_from_path(file_path);
    npMeta = SGLX_readMeta.ReadMeta(strcat(file_name, '.imec0.ap.meta'), file_path);

    [nShank, shankWidth, shankPitch, shankInd, ...
        xCoord, yCoord, connected] = geomMapToGeom(npMeta);
    
    xCoord = shankInd*shankPitch + xCoord;
    xCoord = xCoord-27; %offset from edge of NP2 probe
    
    padIndices = get_pad_indices(npMeta);

    shankI = unique(shankInd);

    isActive = shankInd == activeShank;
    xActive = xCoord(isActive);
    yActive = yCoord(isActive);
    modActive =  padMod(isActive);

    depthVals = unique(yActive);
    depthPitch = median(diff(depthVals));
    depthMod = zeros(size(depthVals));
    for i = 1:numel(depthMod)
        depthMod(i) = mean(modActive(yActive==depthVals(i)), 'omitnan');
    end

    depthMod(isnan(depthMod)) = 1;
    depthMod = movmedian(depthMod, 5);
    depthMod = [0; depthMod; 0];
    depthVals = [min(depthVals)-depthPitch; depthVals; max(depthVals)+depthPitch];

    aboveThresh = single((depthMod-thresh >0));
    [~, locs, w] = findpeaks(aboveThresh, depthVals, ...
        "MinPeakWidth", 150); % LMAN should be at least 150 um across
    [~, I] = sort(w);

    if isempty(locs)
        lmanBounds = [NaN NaN];
        
    else

        startDepth = locs(I(end))-depthPitch/2;
        endDepth = depthVals(find(depthVals>startDepth & aboveThresh<1, 1))-depthPitch/2;
        
        % As Spikes from LMAN neurons are detected on pads above and below
        % that neuron (~2) in each direction, we reduce the bounds by the
        % spacing of 2 rows on each side
        boundReduction = 2 * depthPitch;
    
        if startDepth <= depthVals(2)
            fprintf("Railing at the bottom.\n");
        else
           startDepth = startDepth + boundReduction;
        end
        if endDepth >= depthVals(end-1)
            fprintf("Railing at the top.\n")
        else
            endDepth = endDepth - boundReduction;
        end
    
        lmanBounds = [startDepth endDepth];

        % Remove spurious, low peaks
        minPlateau = 1.6; 
        inRun = depthVals > lmanBounds(1) & depthVals < lmanBounds(2);
        plateau = median(depthMod(inRun));
        if plateau < minPlateau
            fprintf("Shank %d: run rejected (plateau burst index %.2f < %.1f).\n", ...
                activeShank, plateau, minPlateau);
            lmanBounds = [NaN NaN];
        end

    end

    padSize = 80;
    scatter3(plotAx, xCoord, yCoord, padIndices, padSize, padMod, "MarkerFaceColor", "flat", 'MarkerEdgeColor','w');
    view([0 90]);
    colormap(colorcet('L20'));
    clim([0 1]*prctile(modActive,99));
    axis equal;
    xlim([min(xCoord)-60 max(xCoord)+60]);
    ylim([min(yCoord)-20 max(yCoord)+20]);
    yline(lmanBounds, '--w');
    xlabel('AP distance (microns)');
    ylabel('DV distance (microns)');
    cb = colorbar;
    cb.Label.String = 'Burst index';
    isEven = mod(padIndices, 2)==0;
    textOffset = 20;
    text(xCoord(isEven)-textOffset, yCoord(isEven), num2str(padIndices(isEven)), 'HorizontalAlignment', 'right', 'Color', 'k');
    text(xCoord(~isEven)+textOffset, yCoord(~isEven), num2str(padIndices(~isEven)), 'HorizontalAlignment', 'left', 'Color', 'k');
    set(gca, 'Color', 'k');
end
