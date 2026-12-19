function fields=bl_unpack(bits,widths)
% Inverse of bl_pack; bits is N-by-sum(widths).
N=size(bits,1); fields=zeros(N,numel(widths),'uint64'); col=0;
for f=1:numel(widths)
    for j=1:widths(f)
        fields(:,f)=bitor(bitshift(fields(:,f),1),uint64(bits(:,col+j)));
    end
    col=col+widths(f);
end
end
