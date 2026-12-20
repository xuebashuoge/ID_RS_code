function result=bl_noisy(task,out)
%BL_NOISY Packed tags of every scheme over BPSK-AWGN with the paper's DVB-S2
% rate-1/3 LDPC frame (G=360 tags of nt=60 bits). Messages and the noise
% vector are the streams of the paper's BFC campaign, and every scheme in a
% frame is sent through the same noise vector.
% task.negatives='adversarial' (ID, RS tagging only) replaces every negative
% by target XOR bl_adversary(s): its noiseless FP equals the scheme's bound.
assert(strcmp(task.kind,'noisy') && task.nt==60 && task.G==360);
schemes=cellstr(task.schemes);
adversarial=isfield(task,'negatives') && strcmp(task.negatives,'adversarial');
assert(~adversarial || strcmp(task.family,'id'),'Worst-case negatives are built for ID only');
d=bl_family(task,task.G); [~,support_bits]=ft_support(d);
labels=mod((1:d.G)',2)==1;
enc=ldpcEncoderConfig(dvbs2ldpc(task.ldpc_rate)); dec=ldpcDecoderConfig(enc,'bp');
assert(enc.BlockLength==64800 && abs(task.ldpc_rate-1/3)<1e-12);
payload=d.G*task.nt; assert(payload<=enc.NumInformationBits);
for k=1:numel(schemes)
    sch{k}=bl_scheme(task.family,schemes{k},task.nt); %#ok<AGROW>
    support{k}=bl_prepare(sch{k},support_bits); %#ok<AGROW>
    if adversarial
        worst{k}=xor(support_bits(1,:),bl_adversary(sch{k},d.m)); %#ok<AGROW>
        assert(~ft_labels(worst{k},d,support_bits(1,:)),'Worst-case message is positive');
    end
end
source=RandStream('Threefry','Seed',task.source_seed);
noise=RandStream('Threefry','Seed',task.noise_seed);
path=fullfile(out,task.output);
if isfile(path)
    saved=load(path); result=saved.result; assert(isequal(result.task,task));
    if result.complete, return; end
else
    result=struct('task',task,'schemes',{schemes},'complete',false,'frames_done',0, ...
        'runtime_seconds',0,'snr_definition','Es/N0; real AWGN variance N0/2');
    result.columns={'negative','positive','fp','fn','payload_fer', ...
        'information_fer','noiseless_fp','iterations'};
    result.per_frame=zeros(task.frames,8,numel(schemes),'uint32');
end
previous=result.runtime_seconds; timer=tic; N0=10^(-task.snr_db/10);
for frame=result.frames_done+1:task.frames
    global_frame=task.first_frame+frame-1;
    source.Substream=global_frame;
    bits=sample_messages(source,d,support_bits,labels);
    for k=1:numel(schemes)
        s=sch{k};
        if adversarial, bits(~labels,:)=repmat(worst{k},sum(~labels),1); end
        positions=RandStream('Threefry','Seed',task.position_seed+k);
        positions.Substream=global_frame;
        [fields,tagbits]=bl_encode(s,bl_prepare(s,bits),positions);
        noiseless=bl_decide(s,support{k},fields);
        assert(all(noiseless(labels)),'False negative without channel noise');
        info=false(enc.NumInformationBits,1);
        info(1:payload)=reshape(tagbits.',[],1);
        encoded=ldpcEncode(info,enc);
        noise.Substream=task.snr_index*2^32+global_frame; % same noise per scheme
        rx=1-2*double(encoded)+sqrt(N0/2)*randn(noise,size(encoded));
        [decoded,iterations]=ldpcDecode(4*rx/N0,dec,50,'OutputFormat','info', ...
            'DecisionType','hard','Termination','early','Multithreaded',true);
        decoded=logical(decoded);
        received=bl_unpack(reshape(decoded(1:payload),task.nt,[]).',s.widths);
        estimated=noiseless;
        changed=any(received~=fields,2);
        if any(changed)
            estimated(changed)=bl_decide(s,support{k},received(changed,:));
        end
        result.per_frame(frame,:,k)=uint32([sum(~labels),sum(labels), ...
            sum(estimated&~labels),sum(~estimated&labels), ...
            any(decoded(1:payload)~=info(1:payload)),any(decoded~=info), ...
            sum(noiseless&~labels),iterations]);
    end
    result.frames_done=frame;
    if mod(frame,50)==0 || frame==task.frames || toc(timer)>task.runtime_limit
        result=finish_counts(result,previous+toc(timer)); ft_save(path,result);
        fprintf('%s SNR %.2f frames %d/%d %.1fs\n',task.family,task.snr_db, ...
            frame,task.frames,toc(timer));
    end
    if toc(timer)>task.runtime_limit, break; end
end
result=finish_counts(result,previous+toc(timer)); ft_save(path,result);
assert(result.complete,'FT:Incomplete','Checkpoint saved; resubmit this task.');
end

function bits=sample_messages(stream,d,support_bits,labels)
% Identical stream use to ft_task_comparison, so messages match the paper.
bits=false(d.G,d.m);
positive=find(labels); negative=find(~labels);
bits(positive,:)=support_bits(randi(stream,d.S,numel(positive),1),:);
while ~isempty(negative)
    proposals=rand(stream,numel(negative),d.m)>.5;
    accepted=~ft_labels(proposals,d,support_bits(1,:));
    bits(negative(accepted),:)=proposals(accepted,:);
    negative=negative(~accepted);
end
end

function result=finish_counts(result,runtime)
result.runtime_seconds=runtime;
names={'negative_trials','positive_trials','false_positives','false_negatives', ...
    'payload_frame_errors','information_frame_errors','noiseless_false_positives'};
for k=1:numel(result.schemes)
    totals=sum(double(result.per_frame(1:result.frames_done,:,k)),1);
    c=cell2struct(num2cell(totals(1:7)),names,2);
    c.frames=result.frames_done; c.scheme=result.schemes{k};
    c.balanced_error=(totals(3)+totals(4))/max(1,totals(1)+totals(2));
    counts(k)=c; %#ok<AGROW>
end
result.counts=counts;
result.complete=result.frames_done==result.task.frames;
end
