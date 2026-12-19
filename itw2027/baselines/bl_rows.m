function z=bl_rows(z)
% Turn column seeds into row seeds (grid evaluation).
for f=fieldnames(z).', z.(f{1})=reshape(z.(f{1}),1,[]); end
end
