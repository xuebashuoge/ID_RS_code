function test_baselines()
%TEST_BASELINES Smoke test of the baseline tag codes (run on Spartan).
bl_setup(); rng(7); timer=tic;

% GF(2^r): agrees with the paper helper where its polynomial is irreducible,
% and every nonzero a satisfies a^(2^r-1)=1 (true only in a field).
a=uint64(randi(2^23,1,500)-1); b=uint64(randi(2^23,1,500)-1);
assert(isequal(bl_gf_mul(a,b,23,uint64(8388641)), ...
    uint64(gf_mul_vec(uint32(a),uint32(b),23,8388641))));
for r=[6 16 19 24 30 32 38 62]
    poly=bl_poly(irreducible(r));
    x=uint64(randi(2^min(r,52),1,64)-1); x(x==0)=1;
    y=x; for k=1:r-1, y=bl_gf_mul(bl_gf_mul(y,y,r,poly),x,r,poly); end % x^(2^r-1)
    assert(all(y==1),'GF(2^%d) is not a field',r);
    u=uint64(randi(2^min(r,52),1,64)-1); v=uint64(randi(2^min(r,52),1,64)-1);
    assert(isequal(bl_gf_mul(x,bl_xor(u,v),r,poly), ...
        bl_xor(bl_gf_mul(x,u,r,poly),bl_gf_mul(x,v,r,poly))));
end
% The paper helper get_primpoly must be primitive for every r it supports:
% x has order exactly 2^r-1, so alpha^u gives distinct evaluation points.
for r=17:32
    N=2^r-1; poly=uint64(get_primpoly(r));
    assert(gf_pow(2,N,r,poly)==1,'get_primpoly(%d) is not irreducible',r);
    for q=unique(factor(N))
        assert(gf_pow(2,N/q,r,poly)~=1,'get_primpoly(%d) is not primitive',r);
    end
end
% Table Horner (K>=32) equals direct Horner, paired and grid.
c=uint64(randi(2^30,4,40)-1); xp=uint64(randi(2^30,4,1)-1); xg=uint64(randi(2^30,1,5)-1);
poly=bl_poly(irreducible(30));
assert(isequal(bl_horner(c,xp,30,poly),direct(c,xp,30,poly)));
assert(isequal(bl_horner(c,xg,30,poly),direct(c,xg,30,poly)));
assert(isequal(bl_unpack(bl_pack(uint64([5 3 9; 0 7 1]),[3 4 30]),[3 4 30]),uint64([5 3 9; 0 7 1])));
% Prime residues against exact uint64 arithmetic.
bits=rand(20,48)>.5; p=double(primes(2^20)); p=p(end-19:end).';
val=uint64(bits*2.^(47:-1:0).');
assert(isequal(bl_mod_bits(bits,p),double(mod(val,uint64(p)))));
fprintf('Arithmetic checks passed (%.1fs)\n',toc(timer));

families={'id','rank','exact'}; schemes={'rs1','rs1u','rs2','prime'};
for f=1:3
    task=struct('family',families{f},'nt',60);
    if f==2, task.m=150; task.rank_threshold=2000; end
    d=bl_family(task,360); [~,support_bits]=ft_support(d);
    for k=1:numel(schemes)
        for nt=[28 46 60]
            s=bl_scheme(families{f},schemes{k},nt); t0=tic;
            stream=RandStream('Threefry','Seed',nt+10*k);
            support=bl_prepare(s,support_bits);
            pos=support_bits(randi(d.S,40,1),:);
            fields=bl_encode(s,bl_prepare(s,pos),stream);
            assert(all(bl_decide(s,support,fields)),'False negative %s %s %d',families{f},schemes{k},nt);
            if ~strcmp(s.scheme,'prime') % GF(2)-linearity of RS tags
                i=rand(3,d.m)>.5; j=rand(3,d.m)>.5;
                seeds=bl_draw(s,3,stream); z=bl_seeds(s,seeds);
                assert(isequal(bl_hash(s,bl_prepare(s,xor(i,j)),z), ...
                    bitxor(bl_hash(s,bl_prepare(s,i),z),bl_hash(s,bl_prepare(s,j),z))));
            end
            fprintf('%-5s %-5s nt=%d: 40 positives decoded, %.2fs\n',families{f},schemes{k},nt,toc(t0));
        end
    end
end

% Adversarial ID negatives: a difference polynomial with K-1 (rs1) or K2-1
% (rs2, outer) roots collides at exactly those seeds.
d=bl_family(struct('family','id','nt',46)); [~,target]=ft_support(d);
s=bl_scheme('id','rs1',46); roots=uint64(0:s.K-2);
lead=bitshift(uint64(1),s.r-1); % leading coefficient on a real bit
coeffs=from_roots(roots,lead,s.r,s.poly);
i=xor(target,symbols_to_bits(coeffs,s.r,d.m));
z.x=uint64([roots(:); s.K-1+(0:99)']);
h=bl_hash(s,bl_prepare(s,[target;i]),bl_rows(z));
assert(all(h(1,1:s.K-1)==h(2,1:s.K-1)) && ~any(h(1,s.K:end)==h(2,s.K:end)));
s=bl_scheme('id','rs2',46); roots=uint64(0:s.K2-2);
coeffs=from_roots(roots,bitshift(uint64(1),s.r2-1),s.r2,s.poly2);
i=xor(target,symbols_to_bits(coeffs,s.r2,d.m));
z=struct('x2',uint64(roots(1:50)),'x1',uint64(randi(s.n1,1,50)-1));
h=bl_hash(s,bl_prepare(s,[target;i]),z);
assert(all(h(1,:)==h(2,:)));
% The campaign helper bl_adversary, both splits at the noisy nt=60:
% exactly K-1 of the 2^t seeds collide, and no other.
d=bl_family(struct('family','id','nt',60)); [~,target]=ft_support(d);
for name={'rs1','rs1u'}
    s=bl_scheme('id',name{1},60); t0=tic;
    i=xor(target,bl_adversary(s,d.m));
    assert(~ft_labels(i,d,target));
    z.x=uint64([0:s.K-2, s.K-1+(0:199), 2^s.t-200+(0:199)]);
    h=bl_hash(s,bl_prepare(s,[target;i]),bl_rows(z));
    hit=h(1,:)==h(2,:);
    assert(all(hit(1:s.K-1)) && ~any(hit(s.K:end)),'bl_adversary %s',name{1});
    fprintf('  bl_adversary %s nt=60: K-1=%d collisions of 2^%d seeds (%.1fs)\n', ...
        name{1},s.K-1,s.t,toc(t0));
end
fprintf('Adversarial ID constructions collide as predicted\n');

out=tempname; mkdir(out); cleanup=onCleanup(@() rmdir(out,'s'));
for f=1:3
    for k=1:numel(schemes)
        t=struct('kind','noiseless','family',families{f},'scheme',schemes{k},'nt',28, ...
            'seed_group',2,'first_message',1,'messages',4,'positions',512, ...
            'position_seed',20261219,'runtime_limit',600,'output',sprintf('nl_%d_%d.mat',f,k));
        if f==2, t.m=150; t.rank_threshold=2000; end
        t0=tic; result=bl_noiseless(t,out); assert(result.complete);
        fprintf('  noiseless %s/%s nt=28 4 messages: %.1fs\n',families{f},schemes{k},toc(t0));
    end
end
for f=1:3
    for snr=[-5 5]
        t=struct('kind','noisy','family',families{f},'schemes',{schemes},'nt',60,'G',360, ...
            'ldpc_rate',1/3,'frames_per_point',100000,'frames',3,'first_frame',1, ...
            'snr_db',snr,'snr_index',1+(snr>0),'position_seed',20261220, ...
            'runtime_limit',600,'output',sprintf('noisy_%d_%d.mat',f,snr+5), ...
            'source_seed',20261006,'noise_seed',20261008);
        if f==2, t.m=150; t.rank_threshold=2000; t.source_seed=20261001; t.noise_seed=20261003; end
        t0=tic; result=bl_noisy(t,out); assert(result.complete);
        c=result.counts;
        if snr>0, assert(all([c.false_negatives]==0) && all([c.payload_frame_errors]==0)); end
        fprintf('  noisy %s SNR %+d: %.2fs/frame, FER %s, task errors %s\n',families{f},snr, ...
            toc(t0)/3,mat2str([c.payload_frame_errors]),mat2str([c.false_positives]+[c.false_negatives]));
    end
end
% Noisy ID with worst-case negatives, both splits.
t=struct('kind','noisy','family','id','schemes',{{'rs1','rs1u'}},'negatives','adversarial', ...
    'nt',60,'G',360,'ldpc_rate',1/3,'frames_per_point',100000,'frames',3,'first_frame',1, ...
    'snr_db',5,'snr_index',9,'position_seed',20261220,'runtime_limit',600, ...
    'output','noisy_adv.mat','source_seed',20261006,'noise_seed',20261008,'m',100000);
t0=tic; result=bl_noisy(t,out); assert(result.complete); c=result.counts;
assert(all([c.false_negatives]==0) && all([c.negative_trials]==540));
fprintf('  noisy id worst-case SNR +5: %.2fs/frame, FP %s of %s\n',toc(t0)/3, ...
    mat2str([c.false_positives]),mat2str([c.negative_trials]));
fprintf('All baseline smoke tests passed in %.1fs\n',toc(timer));
end

function e=irreducible(r)
% Irreducible polynomials recorded in params.json (checked in Python).
P=jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')),'params.json')));
e=[62 29 0];
for key=fieldnames(P).'
    q=P.(key{1});
    for f={'poly','poly1','poly2'}
        if isfield(q,f{1}) && q.(f{1})(1)==r, e=q.(f{1}); return; end
    end
end
assert(r==62,'No recorded polynomial of degree %d',r);
end

function V=direct(c,x,r,poly)
V=uint64(c(:,end))+zeros(size(x),'uint64');
for k=size(c,2)-1:-1:1, V=bl_xor(bl_gf_mul(V,x,r,poly),c(:,k)); end
end

function c=from_roots(roots,lead,r,poly)
c=lead;
for j=1:numel(roots)
    old=c; c=zeros(1,numel(old)+1,'uint64');
    c(2:end)=old; c(1:end-1)=bitxor(c(1:end-1),bl_gf_mul(old,roots(j),r,poly));
end
end

function bits=symbols_to_bits(symbols,r,m)
K=numel(symbols); bits=false(1,K*r);
for k=1:K, for j=1:r, bits((k-1)*r+j)=bitget(symbols(k),r-j+1)~=0; end, end
assert(~any(bits(m+1:end)),'Padding bit set');
bits=bits(1:m);
end

function y=gf_pow(a,e,r,poly)
% Square-and-multiply a^e in GF(2)[x]/poly with uint64 arithmetic.
y=uint64(1); a=uint64(a);
while e>0
    if mod(e,2)==1, y=bl_gf_mul(y,a,r,poly); end
    a=bl_gf_mul(a,a,r,poly); e=floor(e/2);
end
end
