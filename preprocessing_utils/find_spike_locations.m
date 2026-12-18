
function spikeLoc = find_spike_locations(file_path, file_name)

    %spike locations are calculated by the spikeinterface analyzer for
    %uncurated unit numberings. DO NOT USE for units that are the result of
    %merges in phy, as these do not correspond to original unit outputs

    f = fullfile(file_path, file_name);
    fid = fopen(f,'r'); fseek(fid,192,'bof');
    spikeLoc = fread(fid,[4 Inf],'double=>double')';   % N x 4: [x y z alpha]
    fclose(fid);

end

