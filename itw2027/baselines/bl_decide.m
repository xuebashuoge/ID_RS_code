function decision=bl_decide(s,support,fields)
%BL_DECIDE Region test of received tags against the prepared support rows.
G=size(fields,1); decision=false(G,1);
chunk=max(1,min(G,floor(4e6/max(1,size(support,1)))));
for first=1:chunk:G
    rows=first:min(G,first+chunk-1);
    region=bl_hash(s,support,bl_rows(bl_seeds(s,fields(rows,1:end-1))));
    decision(rows)=any(region==reshape(fields(rows,end),1,[]),1).';
end
end
