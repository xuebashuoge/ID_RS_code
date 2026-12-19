function data=bl_prepare(s,bits)
% Message rows in the representation the scheme hashes.
switch s.scheme
    case 'rs1', data=bl_symbols(bits,s.r,s.K);
    case 'rs2', data=bl_symbols(bits,s.r2,s.K2);
    case 'prime', data=logical(bits);
end
end
