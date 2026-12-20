function delta=bl_adversary(s,m)
%BL_ADVERSARY Worst-case ID difference for RS tagging (rs1 or rs1u): an m-bit
% message delta whose polynomial is monic-like with K-1 distinct roots at the
% evaluation points 0..K-2. By GF(2)-linearity target XOR delta collides with
% the target exactly at those K-1 of the 2^t seeds: FP = (K-1)/2^t = bound.
persistent cache
key=sprintf('k%d_%d_%d_%d',s.r,s.t,s.K,m);
if isempty(cache), cache=struct(); end
if isfield(cache,key), delta=cache.(key); return; end
assert(strcmp(s.scheme,'rs1') && s.K-1<=2^s.t);
c=bitshift(uint64(1),s.r-1); % leading coefficient on its top bit: no padding set
for root=uint64(0:s.K-2)
    old=c; c=zeros(1,numel(old)+1,'uint64');
    c(2:end)=old; c(1:end-1)=bitxor(c(1:end-1),bl_gf_mul(old,root,s.r,s.poly));
end
bits=false(1,s.K*s.r); % c(1) is x^0, stored as the first symbol
for k=1:s.K
    for j=1:s.r, bits((k-1)*s.r+j)=bitget(c(k),s.r-j+1)~=0; end
end
assert(~any(bits(m+1:end)),'Padding bit set');
delta=bits(1:m);
cache.(key)=delta;
end
