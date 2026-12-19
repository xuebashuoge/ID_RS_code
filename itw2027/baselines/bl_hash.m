function h=bl_hash(s,data,z)
%BL_HASH Tag value of each message row at its seeds: column seeds give one
% value per row, row seeds give the full rows-by-seeds grid.
switch s.scheme
    case 'rs1'
        h=bl_horner(data,z.x,s.r,s.poly);
    case 'rs2'
        o=bl_horner(data,z.x2,s.r2,s.poly2);
        mask=bitshift(uint64(1),s.r1)-1;
        coefficient=@(k) bitand(bitshift(o,-(s.r2-k*s.r1)),mask); % k=1 is x^0
        h=coefficient(s.k1);
        for k=s.k1-1:-1:1
            h=bl_xor(bl_gf_mul(h,z.x1,s.r1,s.poly1),coefficient(k));
        end
    case 'prime'
        h=uint64(bl_mod_bits(data,z.p));
end
end
