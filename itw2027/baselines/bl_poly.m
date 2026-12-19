function p=bl_poly(exponents)
% Exponent list (from params.json) to a uint64 polynomial bit mask.
p=uint64(0);
for e=reshape(exponents,1,[]), p=bitset(p,e+1); end
end
