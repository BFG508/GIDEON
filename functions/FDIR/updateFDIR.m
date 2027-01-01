function [FDIR, decision] = updateFDIR(FDIR, sensorName, t, nis, dof, packetValid)
%==========================================================================
% updateFDIR - Update sensor health once per sensor measurement epoch.
%
% Repeated calls for the same sensor and timestamp do not advance persistence
% counters. Multi-observation sensors (e.g. STR stars) must pass one batch NIS
% with the corresponding aggregate DOF.
%==========================================================================

    key=matlab.lang.makeValidName(char(sensorName));
    if ~isfield(FDIR.sensors,key)
        s.state="VALID";s.badCount=0;s.goodCount=0;s.lastNIS=NaN;
        s.lastUpdateTime=-inf;s.lastDOF=NaN;
        FDIR.sensors.(key)=s;
    end
    s=FDIR.sensors.(key);
    previous=s.state;

    sameEpoch=isfinite(s.lastUpdateTime)&&abs(t-s.lastUpdateTime)<=1e-12*max(1,abs(t));
    if packetValid&&isfinite(nis)&&~sameEpoch
        interval=chiSquareInterval(1-FDIR.config.confidence,dof);
        bad=nis>interval(2);
        s.lastNIS=nis;s.lastDOF=dof;s.lastUpdateTime=t;
        if bad
            s.badCount=s.badCount+1;s.goodCount=0;
        else
            s.goodCount=s.goodCount+1;s.badCount=max(s.badCount-1,0);
        end
        if s.state=="VALID"&&s.badCount>=FDIR.config.suspectCount
            s.state="SUSPECT";
        elseif s.state=="SUSPECT"&&s.badCount>=FDIR.config.isolationCount
            s.state="ISOLATED";
        elseif (s.state=="SUSPECT"||s.state=="ISOLATED")&&s.goodCount>=FDIR.config.recoveryCount
            s.state="VALID";s.badCount=0;
        end
    end

    if previous~=s.state
        event.time=t;event.sensor=string(sensorName);event.from=previous;event.to=s.state;event.reason="NIS consistency";
        FDIR.events(end+1)=event;
    end
    FDIR.sensors.(key)=s;
    decision=s;
    decision.useMeasurement=s.state~="ISOLATED";
    decision.sameEpochIgnored=sameEpoch;
end
