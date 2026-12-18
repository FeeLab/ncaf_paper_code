function [snipT_aligned, distVals, snipT] = find_snippets_fast(catgt_path, snippet_path, songTonset, daq_sync, np_sync, np_fs, songLength, chanI, maxSnip)

    file_name = name_from_path(catgt_path);
    npMeta = SGLX_readMeta.ReadMeta(strcat(file_name, '.imec0.ap.meta'), catgt_path);
    
    nChan = str2double(npMeta.nSavedChans);
    nFileSamp = str2double(npMeta.fileSizeBytes)/(2*str2double(npMeta.nSavedChans));
    sizeA = [nChan, nFileSamp];
    m = memmapfile(fullfile(catgt_path, strcat(file_name, '.imec0.ap.bin')), 'Format', {'int16', sizeA, 'x'});
    %chanData = m.Data.x(chanI+1, :);
    
    snippetFiles = dir(fullfile(snippet_path, '*.wav'));
    T = struct2table(snippetFiles);
    T = sortrows(T, 'datenum');
    snippetFiles = table2struct(T);

    chanData = double(m.Data.x(chanI+1, :));
    barcodeTotal = zeros(numel(chanData), 1, 'logical');
    Nbarcode = numel(barcodeTotal)-1;
    for i = 2:Nbarcode
        barcodeTotal(i) = chanData(i)>(chanData(i-1)+chanData(i+1))/2;
    end

    %[y, Fs] = audioread(fullfile(snippet_path, snippetFiles(1).name));

    
    endBuff = 0.0014; %offset needed to correct for BOTM window width and location of peak within template

    tmin = 1;
    Nj = numel(snippetFiles);
    if maxSnip>Nj
        iterVals = 1:Nj;
    else
        iterVals = randsample(Nj, maxSnip)';
    end
    snipT = zeros(numel(iterVals), 1);
    distVals = zeros(numel(iterVals), 1);
    parfor j = 1:numel(iterVals)
        [y, Fs] = audioread(fullfile(snippet_path, snippetFiles(iterVals(j)).name));


        barcode = zeros(numel(y), 1, 'logical');
        for i = 2:numel(barcode)-1
            barcode(i) = y(i)>(y(i-1)+y(i+1))/2;
        end
        barcode(1) = [];
        barcode(end) = [];

        %tmax = min(tmin+searchW, nFileSamp);
        Ncode = numel(barcode);
        tmax = nFileSamp-Ncode+1;
        
        tVals = tmin:tmax;
        tCenter = iterVals(j)/Nj*nFileSamp;
        [B,I] = sort(abs(tVals-tCenter));
        tVals = tVals(I);

        %snipLocated=false;
        snipLocated = false;
        for i = tVals
            %snipLocated = isequal(barcode, barcodeTotal(i:i+Ncode-1));
            snipLocated = all(~xor(barcode, barcodeTotal(i:i+Ncode-1)));
            %snipLocated(i) = sum(~xor(barcode, barcodeTotal(i:i+Ncode-1)));
            if snipLocated
                %distVals(j) = sum(~xor(barcode, barcodeTotal(i:i+Ncode-1)))/numel(barcode);
                distVals(j) = 1;
                snipT(j) = (i+Ncode)/np_fs-endBuff;
                break
            end
        end

        disp(strcat(num2str(j), " of ", num2str(numel(iterVals))));
        if distVals(j)
            disp(strcat("match found"));
        else
            disp(strcat("match failed"));
        end
    end
    
    distVals = distVals(snipT>0);
    snipT = snipT(snipT>0);
    snipT_aligned = align_snippets_to_song(songTonset, snipT, daq_sync, np_sync, np_fs, songLength);

end