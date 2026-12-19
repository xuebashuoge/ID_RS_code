function C=bl_xor(A,B)
% bitxor with explicit expansion of compatible sizes.
A=uint64(A); B=uint64(B);
C=bitxor(A+zeros(size(B),'uint64'),B+zeros(size(A),'uint64'));
end
