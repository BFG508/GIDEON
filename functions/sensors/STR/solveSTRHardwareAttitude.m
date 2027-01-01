function solution = solveSTRHardwareAttitude(fileName, STR, catalog)
%==========================================================================
% solveSTRHardwareAttitude - Attitude from the stars measured by the VHDL.
%
% Inputs:
%   fileName - Text file written by hdl/tb/tbStarField.vhd
%   STR      - Star-tracker configuration used in that image
%   catalog  - Hipparcos catalog propagated to the epoch of the image
%
% Outputs:
%   solution - Structure with two solutions of solveQUESTAttitude, each with
%              its quaternion and the measurements it used:
%              .qIdentified, .measIdentified - Stars identified by the VHDL
%              .qAll, .measAll               - Every measured star that fits
%                                              a catalog star
%
% Method:
%   The VHDL identifies the brightest stars of the image by itself, so the
%   first solution needs no previous attitude. It is then used to predict the
%   position of the rest of the catalog, and each star is paired with its
%   measurement if there is exactly one within 3 px.
%==========================================================================

    data=readmatrix(fileName,'FileType','text','CommentStyle','#','Delimiter',' ');
    if size(data,2)~=6
        error('GIDEON:STRHardwareFile','%s does not have the expected format.',fileName);
    end
    measured=data(data(:,1)==1,:);
    identified=data(data(:,1)==2,:);

    [known,index]=ismember(identified(:,2),double(catalog.hipID(:)));
    if ~all(known)
        error('GIDEON:STRHardwareCatalog','Identified star that is not in the catalog.');
    end
    solution.measIdentified=buildMeasurement(STR,catalog,identified(:,4:6).',index);
    solution.qIdentified=solveQUESTAttitude(solution.measIdentified,1);

    % Pair the catalog with all the measurements, in the sensor frame.
    predicted=STR.dcmB2S*quat2dcm(solution.qIdentified)*catalog.rECI;
    visible=find(catalog.magnitude(:).'<=STR.magnitudeLimit & predicted(3,:)>0);
    radius=3*STR.pixelSize/STR.focalLength;
    rays=measured(:,4:6).';
    near=false(numel(visible),size(rays,2));
    for k=1:size(rays,2)
        near(:,k)=vecnorm(predicted(:,visible)-rays(:,k)).'<radius;
    end
    near(:,sum(near,1)~=1)=false;
    near(sum(near,2)~=1,:)=false;
    [row,column]=find(near);
    solution.measAll=buildMeasurement(STR,catalog,rays(:,column),visible(row));
    solution.qAll=solveQUESTAttitude(solution.measAll,1);
end

function meas=buildMeasurement(STR,catalog,rS,index)
    magnitude=reshape(catalog.magnitude(index),1,[]);
    sigmaPix=max(STR.centroidFloor,STR.centroidAccuracy*10.^(0.2*(magnitude-STR.magnitudeLimit)));
    meas.nStars=numel(index);
    meas.starID=index(:).';
    meas.rBody=STR.dcmB2S.'*(rS./vecnorm(rS));
    meas.rECIRef=catalog.rECI(:,index);
    meas.magnitude=magnitude;
    meas.weights=((STR.focalLength/STR.pixelSize)./sigmaPix).'.^2;
end
