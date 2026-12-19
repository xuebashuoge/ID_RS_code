function S=bl_symbols(bits,r,K)
%BL_SYMBOLS MSB-first bit rows (right zero padded to K*r) to uint64 symbols.
[N,m]=size(bits); assert(r<=62 && m<=K*r);
bits=[logical(bits) false(N,K*r-m)];
B=reshape(bits.',r,K*N);
S=zeros(1,K*N,'uint64');
for j=1:r, S=bitor(bitshift(S,1),uint64(B(j,:))); end
S=reshape(S,K,N).';
end
