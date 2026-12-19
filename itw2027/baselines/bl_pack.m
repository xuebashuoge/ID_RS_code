function bits=bl_pack(fields,widths)
% N-by-F uint64 fields to MSB-first bits, field f using widths(f) bits.
fields=uint64(fields); N=size(fields,1); bits=false(N,sum(widths)); col=0;
for f=1:numel(widths)
    w=widths(f); assert(all(fields(:,f)<bitshift(uint64(1),w)));
    for j=1:w, bits(:,col+j)=bitget(fields(:,f),w-j+1)~=0; end
    col=col+w;
end
end
