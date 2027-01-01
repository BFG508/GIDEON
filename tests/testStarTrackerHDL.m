function tests = testStarTrackerHDL
%==========================================================================
% testStarTrackerHDL - Define tests of the data shared with the VHDL.
%
% Inputs:
%   None
%
% Outputs:
%   tests - MATLAB function-based test suite
%
% Coverage:
%   - Attitude solved from the stars measured and identified by the VHDL
%   - Scene and guide catalog files consistent with the MATLAB model
%   - Optics of the VHDL equal to initializeSTR
%
% Notes:
%   The VHDL itself is tested with GHDL, in hdl/tb.
%==========================================================================

    tests=functiontests(localfunctions);
end

function setupOnce(testCase)
    cfg=setupGideon(1234,false);
    STR=initializeSTR(1);
    catalog=loadHipparcosStellarCatalog(8.0);
    testCase.TestData.catalog=propagateHipparcosCatalog(catalog,datetime(2026,1,1,'TimeZone','UTC'));
    testCase.TestData.STR=STR;
    testCase.TestData.hdl=fullfile(cfg.root,'hdl');
    testCase.TestData.scene=fullfile(cfg.root,'hdl','tb','vectors','starField.txt');
    testCase.TestData.result=fullfile(cfg.root,'hdl','tb','vectors','starFieldResult.txt');
end

function testAttitudeFromVHDL(testCase)
    d=testCase.TestData;
    qTrue=readSTRSceneAttitude(d.scene);
    solution=solveSTRHardwareAttitude(d.result,d.STR,d.catalog);
    toArcsec=3600*180/pi;
    verifyGreaterThanOrEqual(testCase,solution.measIdentified.nStars,5);
    verifyLessThan(testCase,toArcsec*norm(attitudeErrorVector(solution.qIdentified,qTrue)),30);
    verifyGreaterThan(testCase,solution.measAll.nStars,70);
    verifyLessThan(testCase,toArcsec*norm(attitudeErrorVector(solution.qAll,qTrue)),15);
end

function testSceneMatchesModel(testCase)
    d=testCase.TestData;
    fileName=[tempname '.txt'];
    cleanup=onCleanup(@()delete(fileName));
    exportSTRTestVectors(fileName);
    verifyEqual(testCase,readNumbers(fileName),readNumbers(d.scene),'AbsTol',2e-6);
end

function testGuideCatalogMatchesHipparcos(testCase)
    d=testCase.TestData;
    lines=readlines(fullfile(d.hdl,'data','guideStars.mem'),'EmptyLineRule','skip');
    stars=char(lines);
    hip=hex2dec(stars(:,1:5));
    r=zeros(3,numel(hip));
    for k=1:3
        value=hex2dec(stars(:,6*k+(0:5)));
        value(value>=2^23)=value(value>=2^23)-2^24;
        r(k,:)=value/2^22;
    end
    [known,index]=ismember(hip,double(d.catalog.hipID(:)));
    verifyTrue(testCase,all(known));
    verifyEqual(testCase,r,d.catalog.rECI(:,index),'AbsTol',2^-22);

    pairs=char(readlines(fullfile(d.hdl,'data','guidePairs.mem'),'EmptyLineRule','skip'));
    cosine=hex2dec(pairs(:,1:6))/2^22;
    first=hex2dec(pairs(:,7:9))+1;
    second=hex2dec(pairs(:,10:12))+1;
    verifyTrue(testCase,issorted(cosine));
    verifyEqual(testCase,cosine,sum(r(:,first).*r(:,second),1).','AbsTol',2e-6);

    package=fileread(fullfile(d.hdl,'rtl','guideCatalogPkg.vhd'));
    verifyTrue(testCase,contains(package,sprintf('GUIDE_STARS : positive := %d;',numel(hip))));
    verifyTrue(testCase,contains(package,sprintf('GUIDE_PAIRS : positive := %d;',numel(cosine))));
end

function testVHDLOptics(testCase)
    d=testCase.TestData;
    focal=round(1024*d.STR.focalLength/d.STR.pixelSize);
    for name=["starTrackerTop","starTrackerIdTop"]
        code=fileread(fullfile(d.hdl,'rtl',name+".vhd"));
        verifyTrue(testCase,~isempty(regexp(code,sprintf('FOCAL_Q10\\s*: positive := %d;',focal),'once')));
        verifyTrue(testCase,~isempty(regexp(code,sprintf('IMAGE_WIDTH\\s*: positive := %d;',d.STR.resolution(1)),'once')));
    end
end

function values=readNumbers(fileName)
    text=regexprep(fileread(fileName),'#[^\n]*\n','');
    values=sscanf(text,'%f');
end
