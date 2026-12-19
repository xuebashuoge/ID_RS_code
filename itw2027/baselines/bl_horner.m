function V=bl_horner(coeffs,x,r,poly)
%BL_HORNER Evaluate ascending-coefficient rows at x: x N-by-1 pairs each row
% with its own point; x 1-by-P evaluates every row at every point (N-by-P).
% Long polynomials multiply by the fixed point x through byte tables
% (multiplication by x is GF(2)-linear), about 7x fewer array operations.
K=size(coeffs,2);
coeffs=uint64(coeffs);
V=coeffs(:,K)+zeros(size(x),'uint64');
if K<32
    for k=K-1:-1:1
        V=bl_xor(bl_gf_mul(V,x,r,poly),coeffs(:,k));
    end
    return
end
nb=ceil(r/8); n=numel(x);
values=uint64(0:255).';
tables=zeros(256,n,nb,'uint64');
for j=1:nb
    shifted=bitshift(values,8*(j-1));
    shifted(shifted>=bitshift(uint64(1),r))=0; % never indexed
    tables(:,:,j)=bl_gf_mul(shifted,reshape(uint64(x),1,[]),r,poly);
end
if size(x,1)>1, column=repmat((1:n)',1,size(V,2)); else, column=repmat(1:n,size(V,1),1); end
base=256*(column-1);
offset=256*n*(0:nb-1);
for k=K-1:-1:1
    acc=coeffs(:,k)+zeros(size(V),'uint64');
    for j=1:nb
        byte=double(bitand(bitshift(V,-8*(j-1)),uint64(255)));
        acc=bitxor(acc,tables(byte+base+1+offset(j)));
    end
    V=acc;
end
end
