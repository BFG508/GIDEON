function model = buildVectorBatchMeasurementMEKF(EKF, packets)
%==========================================================================
% buildVectorBatchMeasurementMEKF - Assemble a statistically consistent
%                                    batch of physical vector observations.
%
% MAG contributes a full calibrated field vector [nT] with 3 DOF. Unit-vector
% sensors contribute two tangent-plane DOF. Independent packet covariances
% populate diagonal blocks. STR packets from one exposure may additionally
% carry commonFrameCovBody, producing the correct cross-star covariance.
%==========================================================================

    if ~iscell(packets),packets={packets};end
    keep=false(1,numel(packets));
    for i=1:numel(packets)
        p=packets{i};
        keep(i)=~isempty(p)&&p.valid&&isfield(p,'metadata')&& ...
            isfield(p.metadata,'referenceECI')&&isnumeric(p.value)&&numel(p.value)==3;
    end
    packets=packets(keep);nObs=numel(packets);

    rowCount=0;rows=cell(1,nObs);kind=strings(1,nObs);
    for i=1:nObs
        if upper(string(packets{i}.type))=="MAG"
            d=3;kind(i)="DIMENSIONAL";
        else
            d=2;kind(i)="DIRECTION";
        end
        rows{i}=rowCount+(1:d);rowCount=rowCount+d;
    end

    model.packets=packets;model.dof=rowCount;
    model.y=zeros(rowCount,1);model.H=zeros(rowCount,numel(EKF.x));
    model.R=zeros(rowCount);model.pred=zeros(3,nObs);model.T=cell(1,nObs);
    model.commonJ=cell(1,nObs);model.commonID=strings(1,nObs);model.commonP=cell(1,nObs);
    model.rows=rows;model.kind=kind;

    for i=1:nObs
        p=packets{i};idx=rows{i};
        [pred,H3]=buildVectorMeasurementModelMEKF(EKF,p);
        model.pred(:,i)=pred;
        if kind(i)=="DIMENSIONAL"
            z=p.value(:);
            model.y(idx)=z-pred;
            model.H(idx,:)=H3;
            model.R(idx,idx)=symmetricPSD(p.R);
            model.T{i}=eye(3);
        else
            z=p.value(:);z=z/norm(z);
            T=tangentBasis(pred);model.T{i}=T;
            model.y(idx)=T'*(z-pred);
            model.H(idx,:)=T'*H3;
            model.R(idx,idx)=symmetricPSD(T'*p.R*T);

            if isfield(p.metadata,'commonFrameID')&&isfield(p.metadata,'commonFrameCovBody')
                model.commonID(i)=string(p.metadata.commonFrameID);
                model.commonP{i}=p.metadata.commonFrameCovBody;
                % A shared active small rotation eps_B gives du=-[u]x eps_B.
                model.commonJ{i}=T'*(-skew3(pred));
            end
        end
    end

    ids=unique(model.commonID(model.commonID~=""),'stable');
    for g=1:numel(ids)
        members=find(model.commonID==ids(g));
        if isempty(members),continue;end
        P=model.commonP{members(1)};P=(P+P')/2;
        for a=1:numel(members)
            ia=members(a);ra=rows{ia};
            for b=1:numel(members)
                ib=members(b);rb=rows{ib};
                model.R(ra,rb)=model.R(ra,rb)+model.commonJ{ia}*P*model.commonJ{ib}';
            end
        end
    end
    model.R=symmetricPSD(model.R);
end

function T=tangentBasis(u)
    u=u/norm(u);reference=[1;0;0];if abs(dot(reference,u))>0.9,reference=[0;1;0];end
    t1=cross(u,reference);t1=t1/norm(t1);t2=cross(u,t1);t2=t2/norm(t2);T=[t1,t2];
end
