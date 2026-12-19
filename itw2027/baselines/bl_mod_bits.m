function R=bl_mod_bits(bits,p)
%BL_MOD_BITS int(bits) mod p for MSB-first rows; p N-by-1 (paired) or
% 1-by-P (every row against every modulus). Exact in double for p<2^31.
assert(all(p(:)<2^31) && all(p(:)>=2));
[N,m]=size(bits); C=ceil(m/16);
bits=[false(N,16*C-m) logical(bits)];
vals=reshape(2.^(15:-1:0)*reshape(double(bits.'),16,[]),C,N).';
R=zeros(size(vals(:,1)+p));
for c=1:C, R=mod(R*65536+vals(:,c),p); end
end
