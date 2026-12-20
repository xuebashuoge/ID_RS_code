function s=bl_scheme(family,scheme,nt)
%BL_SCHEME Tag-code parameters from params.json (written by baselines.py).
persistent P
if isempty(P)
    P=jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')),'params.json')));
end
key=sprintf('%s_%s_%d',family,scheme,nt);
assert(isfield(P,key),'BL:NoParams','No parameters for %s',key);
s=P.(key);
switch scheme
    case 'rs1', s.poly=bl_poly(s.poly); s.widths=[s.t s.r];
    case 'rs2', s.poly1=bl_poly(s.poly1); s.poly2=bl_poly(s.poly2);
        s.widths=[s.t2 s.t1 s.r1];
    case 'prime', s.widths=[s.s s.b]; assert(s.b<=31);
    otherwise, error('BL:Scheme','Unknown scheme %s',scheme);
end
assert(sum(s.widths)==nt);
end
