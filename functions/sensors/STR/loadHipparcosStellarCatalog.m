function catalog = loadHipparcosStellarCatalog(magnitudeLimit, reloadFlag)
%==========================================================================
% loadHipparcosStellarCatalog: Load and filter Hipparcos star catalog with
%                              automatic caching in data/ folder.
%
% Inputs:
%   magnitudeLimit - Absolute magnitude upper limit for filtering.
%   reloadFlag     - Boolean flag to bypass cached .mat file and force
%                     re-parsing of hipMain.dat (default: false).
%
% Outputs:
%   catalog         - Structure containing filtered star data:
%                     .hipID      - Nx1 Hipparcos identifiers (integer).
%                     .RA          - Nx1 Right Ascension, J2000     [deg].
%                     .DEC         - Nx1 Declination, J2000         [deg].
%                     .magnitude   - Nx1 Visual magnitude           [mag].
%                     .pmRA        - Nx1 Proper motion in RA*cos(δ) [mas/yr].
%                     .pmDEC       - Nx1 Proper motion in DEC       [mas/yr].
%                     .rECI        - 3xN unit vectors in ECI frame (J2000).
%
% Method:
%   First call: parses hipMain.dat (VizieR I/239 fixed-width format),
%   filters by magnitude, converts to ECI unit vectors, and saves to
%   data/hipparcosMagX.X.mat. Subsequent calls load the .mat file.
%
% Notes:
%   - Requires hipMain.dat (50.8 MB) in data/ or root dir.
%   - Download: http://cdsarc.u-strasbg.fr/ftp/cats/I/239/hip_main.dat
%   - Cached files: data/hipparcosMagX.X.mat (magnitude-specific).
%   - Creates data/ folder automatically if missing.
%==========================================================================

    % Validate and set default inputs
    if nargin < 2
        reloadFlag = false;
    end

    % Ensure data/ directory exists
    dataDir = fullfile(gideonRoot(), 'data');
    if ~exist(dataDir, 'dir')
        mkdir(dataDir);
        fprintf('Created directory: %s/\n', dataDir);
    end

    % Define cached file path in data/ folder
    matFile = fullfile(dataDir, sprintf('hipparcosMag%.1f.mat', magnitudeLimit));

    % Attempt to load pre-filtered catalog from cache
    if exist(matFile, 'file') && ~reloadFlag
        fprintf('\n=== Loading cached Hipparcos catalog ===\n');
        fprintf('File: %s\n', matFile);

        load(matFile, 'catalog', 'nStars', 'magnitudeLimitSaved');

        % Validate magnitude consistency
        if magnitudeLimitSaved ~= magnitudeLimit
            warning('Cached magnitude limit (%.1f) mismatch. Re-parsing...', magnitudeLimitSaved);
        else
            fprintf('Loaded: %d stars with M <= %.1f\n', nStars, magnitudeLimit);
            return;
        end
    end

    % Cache miss: locate and parse raw hipMain.dat
    fprintf('=== Parsing hipMain.dat (VizieR I/239) ===\n');

    % Search for hipMain.dat in data/ folder first, then root
    hipFileRoot = fullfile(gideonRoot(), 'hipMain.dat');
    hipFileData = fullfile(dataDir, 'hipMain.dat');

    if exist(hipFileData, 'file')
        hipFile = hipFileData;
    elseif exist(hipFileRoot, 'file')
        hipFile = hipFileRoot;
    else
        error(['File not found: hipMain.dat\n' ...
               'Expected locations:\n' ...
               '  - %s\n' ...
               '  - %s\n' ...
               'Download from: http://cdsarc.u-strasbg.fr/ftp/cats/I/239/hip_main.dat'], ...
               hipFileData, hipFileRoot);
    end

    fprintf('Reading from: %s\n', hipFile);

    % Detect an unmaterialized Git LFS pointer explicitly.
    fidCheck = fopen(hipFile, 'r');
    firstLine = '';
    if fidCheck ~= -1
        firstLine = fgetl(fidCheck);
        fclose(fidCheck);
    end
    if ischar(firstLine) && startsWith(strtrim(firstLine), 'version https://git-lfs.github.com/spec/v1')
        error('GIDEON:GitLFSRequired', [ ...
            'data/hipMain.dat is a Git LFS pointer, not the raw Hipparcos catalog. ', ...
            'Run `git lfs pull` before rebuilding the cache or using a new magnitude limit.']);
    end

    fid = fopen(hipFile, 'r');
    if fid == -1
        error('Failed to open file: %s', hipFile);
    end

    fprintf('Parsing fixed-width ASCII...\n');
    tStart = tic;

    % Pre-allocate buffers for full catalog (118218 entries)
    bufferSize = 120000;
    hipIDBuf  = zeros(bufferSize, 1);
    raBuf      = zeros(bufferSize, 1);
    decBuf     = zeros(bufferSize, 1);
    mBuf       =   nan(bufferSize, 1);
    pmRABuf    = zeros(bufferSize, 1);
    pmDECBuf   = zeros(bufferSize, 1);

    nRead = 0;
    while ~feof(fid)
        line = fgetl(fid);

        if ischar(line) && length(line) >= 150
            nRead = nRead + 1;

            % Parse fixed-width columns (VizieR I/239 byte alignment)
            hipStr  = strtrim(line(9:14));   % HIP identifier
            mStr    = strtrim(line(42:46));  % Absolute magnitude
            raStr   = strtrim(line(52:63));  % RA (ICRS, J2000)
            decStr  = strtrim(line(65:76));  % DEC (ICRS, J2000)
            pmRAStr = strtrim(line(88:95));  % PM in RA*cos(δ)
            pmDEStr = strtrim(line(97:104)); % PM in DEC

            % Convert to numeric (skip if empty/invalid)
            if ~isempty(hipStr),  hipIDBuf(nRead) = str2double(hipStr);  end
            if ~isempty(mStr),    mBuf(nRead)      = str2double(mStr);    end
            if ~isempty(raStr),   raBuf(nRead)     = str2double(raStr);   end
            if ~isempty(decStr),  decBuf(nRead)    = str2double(decStr);  end
            if ~isempty(pmRAStr), pmRABuf(nRead)   = str2double(pmRAStr); end
            if ~isempty(pmDEStr), pmDECBuf(nRead)  = str2double(pmDEStr); end
        end

        % Progress indicator every 20k entries
        if mod(nRead, 20000) == 0
            fprintf('  %d entries parsed...\n', nRead);
        end
    end

    fclose(fid);
    tParse = toc(tStart);

    fprintf('Parsing complete: %d entries in %.2f sec\n', nRead, tParse);

    % Trim buffers to actual read size
    hipIDBuf =  hipIDBuf(1:nRead);
    raBuf     =      raBuf(1:nRead);
    decBuf    =     decBuf(1:nRead);
    mBuf      =       mBuf(1:nRead);
    pmRABuf   =    pmRABuf(1:nRead);
    pmDECBuf  =   pmDECBuf(1:nRead);

    % Filter by magnitude limit (exclude NaN and out-of-range)
    fprintf('Filtering M <= %.1f...\n', magnitudeLimit);

    validMask = ~isnan(mBuf) & (mBuf <= magnitudeLimit);

    catalog.hipID    = hipIDBuf(validMask);
    catalog.RA        = raBuf(validMask);
    catalog.DEC       = decBuf(validMask);
    catalog.magnitude = mBuf(validMask);
    catalog.pmRA      = pmRABuf(validMask);
    catalog.pmDEC     = pmDECBuf(validMask);

    nStars = length(catalog.hipID);
    fprintf('Filtered catalog: %d stars\n', nStars);

    % Convert spherical coordinates to ECI unit vectors (J2000)
    % rECI = [cos(δ)*cos(α), cos(δ)*sin(α), sin(δ)]^T
    catalog.rECI = [cosd(catalog.DEC) .* cosd(catalog.RA), ...
                    cosd(catalog.DEC) .* sind(catalog.RA), ...
                    sind(catalog.DEC)]';

    % Save filtered catalog to .mat in data/ folder
    fprintf('Saving to cache: %s\n', matFile);
    magnitudeLimitSaved = magnitudeLimit;
    save(matFile, 'catalog', 'nStars', 'magnitudeLimitSaved', '-v7.3');

    fileInfo = dir(matFile);
    fprintf('Cache size: %.2f MB\n', fileInfo.bytes / 1e6);

    % Print catalog statistics
    fprintf('\n--- Catalog Statistics ---\n');
    fprintf('  Magnitude range:  [%6.2f, %6.2f]\n'    ,  min(catalog.magnitude), max(catalog.magnitude));
    fprintf('  Magnitude mean:   %6.2f ± %.2f\n'      , mean(catalog.magnitude), std(catalog.magnitude));
    fprintf('  RA coverage:      [%7.2f, %7.2f] deg\n',         min(catalog.RA),        max(catalog.RA));
    fprintf('  DEC coverage:     [%7.2f, %7.2f] deg\n',        min(catalog.DEC),       max(catalog.DEC));

    % Proper motion statistics (exclude outliers |PM| > 1000 mas/yr)
    pmRAValid  = catalog.pmRA( abs( catalog.pmRA) < 1000);
    pmDECValid = catalog.pmDEC(abs(catalog.pmDEC) < 1000);
    fprintf('  PM RA (typical):  %6.2f ± %.2f mas/yr\n',  mean(pmRAValid),  std(pmRAValid));
    fprintf('  PM DEC (typical): %6.2f ± %.2f mas/yr\n', mean(pmDECValid), std(pmDECValid));

    % Magnitude distribution histogram
    magBins   = 0:1:7;
    magCounts = histcounts(catalog.magnitude, magBins);
    fprintf('\n  Magnitude distribution:\n');
    for i = 1:length(magCounts)
        fprintf('    [%d, %d) mag: %5d stars\n', magBins(i), magBins(i+1), magCounts(i));
    end

    % Verify known bright stars (sanity check)
    fprintf('\n--- Verification: Bright Stars ---\n');
    verifyBrightStar(catalog, 60718, 'Acrux');        % Alpha Crucis
    verifyBrightStar(catalog, 21421, 'Aldebaran');    % Alpha Tauri
    verifyBrightStar(catalog, 677,   'Alpheratz');    % Alpha Andromedae
    verifyBrightStar(catalog, 97649, 'Altair');       % Alpha Aquilae
    verifyBrightStar(catalog, 62434, 'Becrux');       % Beta Crucis (Mimosa)
    verifyBrightStar(catalog, 25336, 'Bellatrix');    % Gamma Orionis
    verifyBrightStar(catalog, 27989, 'Betelgeuse');   % Alpha Orionis
    verifyBrightStar(catalog, 61084, 'Gacrux');       % Gamma Crucis
    verifyBrightStar(catalog, 59747, 'Imai');         % Delta Crucis
    verifyBrightStar(catalog, 11767, 'Polaris');      % Alpha Ursae Minoris
    verifyBrightStar(catalog, 70890, 'Proxima Cen');  % Proxima Centauri
    verifyBrightStar(catalog, 32349, 'Sirius');       % Alpha Canis Majoris
    verifyBrightStar(catalog, 91262, 'Vega');         % Alpha Lyrae
    verifyBrightStar(catalog, 63608, 'Vindemiatrix'); % Epsilon Virginis

    fprintf('\n=== Catalog ready ===\n');
end

%==========================================================================
% verifyBrightStar: Check presence and properties of a known star.
%==========================================================================
function verifyBrightStar(catalog, hipID, starName)
    idx = find(catalog.hipID == hipID, 1);
    if ~isempty(idx)
        fprintf('  %-12s (HIP %6d): RA = %7.2f°, DEC = %7.2f°, M = %5.2f\n', ...
                starName, hipID, ...
                catalog.RA(idx), catalog.DEC(idx), catalog.magnitude(idx));
    else
        fprintf('  %-12s (HIP %6d): Not in catalog (M > limit)\n', starName, hipID);
    end
end