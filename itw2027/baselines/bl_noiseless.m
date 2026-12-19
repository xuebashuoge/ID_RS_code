function result=bl_noiseless(task,out)
%BL_NOISELESS False-positive probability of each sampled negative message.
% Negatives are the paper's noiseless negatives (same ft_sample seeds).
% rs1/rs2: Monte Carlo over task.positions uniform tag seeds shared by all
% messages of (family,scheme,nt). prime: exact, every prime of the window.
assert(strcmp(task.kind,'noiseless'));
s=bl_scheme(task.family,task.scheme,task.nt);
d=bl_family(task); [~,support_bits]=ft_support(d);
path=fullfile(out,task.output);
if isfile(path)
    saved=load(path); result=saved.result; assert(isequal(result.task,task));
    if result.complete, return; end
else
    result=struct('task',task,'scheme',s,'complete',false,'next_unit',1, ...
        'hits',zeros(task.messages,1),'runtime_seconds',0);
end
bits=false(task.messages,d.m);
for j=1:task.messages
    seed=50000000+task.seed_group*1000000+d.family_id*100000+task.first_message+j-1;
    [~,b]=ft_sample(d,support_bits,false,seed); bits(j,:)=b;
end
assert(~any(ft_labels(bits,d,support_bits(1,:))),'Sampled message is not negative');
support=bl_prepare(s,support_bits); negatives=bl_prepare(s,bits);
if strcmp(s.scheme,'prime')
    units=primes(s.window_lo+s.window_length-1); units=units(units>=s.window_lo);
    assert(numel(units)==s.num_primes,'Prime count differs from params.json');
    units=uint64(units(:)-s.window_lo);
    result.estimator='exact enumeration of all window primes';
    chunk=16384;
else
    stream=RandStream('Threefry','Seed',task.position_seed);
    stream.Substream=task.nt; % identical positions in every message shard
    units=bl_draw(s,task.positions,stream);
    result.estimator=sprintf('Monte Carlo, %d shared uniform tag seeds',task.positions);
    chunk=4096;
end
chunk=max(16,min(chunk,floor(1.5e7/(d.S+task.messages))));
result.trials=repmat(size(units,1),task.messages,1);
timer=tic; previous=result.runtime_seconds;
for first=result.next_unit:chunk:size(units,1)
    rows=first:min(first+chunk-1,size(units,1));
    z=bl_rows(bl_seeds(s,units(rows,:)));
    region=bl_hash(s,support,z); values=bl_hash(s,negatives,z);
    if d.S==1
        hit=values==region;
    else
        hit=false(size(values));
        for j=1:numel(rows), hit(:,j)=ismember(values(:,j),region(:,j)); end
    end
    result.hits=result.hits+sum(hit,2);
    result.next_unit=rows(end)+1;
    if toc(timer)>task.runtime_limit, break; end
end
result.runtime_seconds=previous+toc(timer);
result.complete=result.next_unit>size(units,1);
result.fp=result.hits./result.trials;
ft_save(path,result);
fprintf('%s %s nt=%d messages %d-%d: mean FP %.4g, max %.4g, %.1fs\n',task.family, ...
    task.scheme,task.nt,task.first_message,task.first_message+task.messages-1, ...
    mean(result.fp),max(result.fp),result.runtime_seconds);
assert(result.complete,'FT:Incomplete','Checkpoint saved; resubmit this task.');
end
