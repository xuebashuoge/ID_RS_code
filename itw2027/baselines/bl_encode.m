function [fields,bits]=bl_encode(s,data,stream)
%BL_ENCODE Stochastic tags of the message rows: fields N-by-F, bits N-by-nt.
seeds=bl_draw(s,size(data,1),stream);
fields=[seeds bl_hash(s,data,bl_seeds(s,seeds))];
bits=bl_pack(fields,s.widths);
end
