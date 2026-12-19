function z=bl_seeds(s,fields)
%BL_SEEDS Seed columns of tag fields (N-by-F or N-by-(F-1)) to evaluation
% points. Pass fields.' afterwards (via bl_rows) to evaluate on a grid.
fields=uint64(fields);
switch s.scheme
    case 'rs1', z.x=fields(:,1);
    case 'rs2', z.x2=fields(:,1); z.x1=fields(:,2);
    case 'prime', z.p=double(s.window_lo)+double(fields(:,1));
end
end
