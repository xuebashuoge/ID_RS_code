function seeds=bl_draw(s,N,stream)
%BL_DRAW Private randomness of N tags: N-by-(F-1) uint64 seed fields.
switch s.scheme
    case 'rs1'
        seeds=uint64(randi(stream,2^s.t,N,1)-1); % t=r for the even split
    case 'rs2'
        seeds=uint64([randi(stream,2^s.t2,N,1) randi(stream,2^s.t1,N,1)]-1);
    case 'prime' % uniform over the primes of the window, by rejection
        seeds=zeros(N,1); todo=(1:N)';
        while ~isempty(todo)
            offset=randi(stream,2^s.s,numel(todo),1)-1;
            ok=isprime(s.window_lo+offset);
            seeds(todo(ok))=offset(ok); todo=todo(~ok);
        end
        seeds=uint64(seeds);
end
end
