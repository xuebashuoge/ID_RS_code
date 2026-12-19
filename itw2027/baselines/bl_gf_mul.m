function C=bl_gf_mul(A,B,r,poly)
%BL_GF_MUL Multiply in GF(2^r)=GF(2)[x]/poly(x), r<=62, uint64, with
% implicit expansion of compatible sizes (paired columns or a grid).
assert(r>=1 && r<=62);
A=uint64(A); B=uint64(B);
A=A+zeros(size(B),'uint64'); B=B+zeros(size(A),'uint64');
mask=bitshift(uint64(1),r)-1;
low=bitand(uint64(poly),mask);
C=zeros(size(A),'uint64');
for bit=1:r
    C=bitxor(C,A.*bitget(B,bit));
    msb=bitget(A,r);
    A=bitxor(bitand(bitshift(A,1),mask),low.*msb);
end
end
