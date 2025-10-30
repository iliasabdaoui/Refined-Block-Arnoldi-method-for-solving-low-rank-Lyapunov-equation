function [Z,Y,V,pres,tmp] = EBA_lrlyap_BICG(A,B,m_max,tol,period,choix)
%
%
%  [Z,Y,V,pres,tmp] = eba4_lrlyapGM(A,B,m_max,tol,period,choix)
%  allows solving:
%
%  the continuous Lyapunov equation    A*X + X*A^T + B*B^T = 0
%             or
%  the discrete Lyapunov equation      A*X*A^T - X + B*B^T = 0
%  (also called the symmetric Stein equation)
%
%  using the Extended BLOCK ARNOLDI process applied to (A,B).
%
%  Input arguments:
%      A      : Matrix (n,n).
%      B      : Matrix (n,r).
%      m_max  : Maximum dimension of the Krylov subspace.
%      tol    : Desired accuracy (tolerance).
%      period : Interval for the convergence test.
%      choix  : 'c' for the continuous case, 'd' for the discrete case.
%
%  Output arguments:
%      Z      : Factorization of the solution X, i.e. X = Z*Z^T.
%      Y      : Solution of the reduced problem.
%      V      : Krylov basis built by the Extended Block Arnoldi
%               process applied to (A,B).
%      pres   : Stores the residual norm at each period.
%      tmp    : Stores the CPU time at each period.
%
%  Note: The approximate solution of the problem is given by X = V*Y*V'
%
%  In this variant, an iterative method is used to solve the
%  linear systems instead of LU decomposition.

t0 = cputime; tol_trunc = 1.e-12; ires = 1; r = size(B,2); r_1 = 1:r; 
p = 2*r; m = m_max; H = zeros((m+1)*p,m*p); t = H; odds = []; pres = [];  
tmp = []; Id = speye((m+1)*p); %nres = [];

 tol_gm = 1.e-9; maxit_gm = 500;
for i = 1:r
    [iB(:,i),~] = bicgstab(A,B(:,i),tol_gm,maxit_gm);%,LL,UU); 
end 
  
[V(:,1:p),beta] = qr([B, iB],0); ibeta = inv(beta);  
beta = inv(ibeta); beta = beta(1:r,1:r); 

for j = 1:m
    jmp = (j-1)*p+1; j1p = (j+1)*p; jp = j*p; jp1 = jp+1; jr = (j-1)*p+r;
    Up(:,1:r) = A*V(:,jmp:jr); %Up(:,r+1:p) = UA\(LA\V(:,jr+1:jp));
    for i = 1:r
        [Up(:,r+i),~] = bicgstab(A,V(:,jr+i),tol_gm,maxit_gm);%,LL,UU); 
    end 

    for kk = 1:j
         k1 = (kk-1)*p+1; k2 = kk*p;
         H(k1:k2,jmp:jp) = V(:,k1:k2)'*Up; 
         Up = Up - V(:,k1:k2)*H(k1:k2,jmp:jp); 
    end
    if ( j <= m )
       [V(:,jp1:j1p),h] = qr(Up,0); H(jp1:j1p,jmp:jp) = h; 
       hinv = inv(h); 
    end
        
    % Calvul de T = V'*A*V
        
    if ( j == 1 ) 
       dd = 1:r;
       t(1:jp+r,(j-1)*r+1:j*r) = [H(1:p+r,1:r)/ibeta(dd,dd), ...
          speye(p+r,r)/ibeta(dd,dd)]*ibeta(1:p,r+1:p); 
    else
       t(1:jp+p,(j-1)*r+1:j*r) = t(1:jp+p,(j-1)*r+1:j*r) + ...
          H(1:jp+p,jmp:jmp-1+r)*rho; 
    end
    
    odds = [odds, jmp:(jmp-1+r)]; evens = 1:jp; evens(odds) = []; 
    T(1:jp+p,odds) = H(1:jp+p,odds);     
    T(1:jp+r,evens) = t(1:jp+r,1:j*r); 

    t(1:jp+p,j*r+1:(j+1)*r) = (Id(1:jp+p,(jp-r+1):jp)-...
       T(1:jp+p,1:jp)*H(1:jp,jp-r+1:jp))*hinv(r+1:p,r+1:p); 
   
    rho = hinv(1:r,1:r)\hinv(1:r,r+1:p); 
        
    if ( rem(j,period) == 0 ) 
        
       rhs = full(speye(jp,r)*beta*(speye(jp,r)*beta)');

       if (choix == 'c')
          Y = lyap2(full(T(1:jp,1:jp)),-full(T(1:jp,1:jp))',-rhs); 
          pRa = T(jp+1:jp+r,jmp:jp)*Y(jmp:jp,:);
          pRb = T(jp+1:jp+r,jmp:jp)*Y(:,jmp:jp)';
          pRf = sqrt(norm(pRa,'fro')^2+norm(pRb,'fro')^2);  
          pres = [pres pRf]; tmp = [tmp cputime-t0];        
          %X = V(:,1:jp)*Y*V(:,1:jp)'; 
          %R = A*X+X*A'+B*B'; nRfy = norm(R,'fro'); 
       end
       
       if (choix == 'd')
          Y = dlyap(T(1:jp,1:jp),T(1:jp,1:jp)',-rhs);          
          ind_l = jp+1:jp+r; ind_c = (j-1)*p+1:jp; 
          pRab = T(1:jp,1:jp)*Y(:,ind_c)*T(ind_l,ind_c)';
          pRba = T(ind_l,ind_c)*Y(ind_c,:)*T(1:jp,1:jp)';
          pRc  = T(ind_l,ind_c)*Y(ind_c,ind_c)*T(ind_l,ind_c)';
          pRf = norm(pRab,'fro')^2+norm(pRba,'fro')^2+norm(pRc,'fro')^2; 
          pRf = sqrt(pRf); pres = [pres pRf]; tmp = [tmp cputime-t0];
          %X = V(:,1:jp)*Y*V(:,1:jp)'; R = A*X*A'-X+B*B';
          %nRfy = norm(R,'fro');
       end       
       
       %fprintf('%3.0f %4.2e\n',j,pRfy);
       %fprintf('%3.0f %4.2e %4.2e\n',j,pRf,nRfy);
       
       if (j == 1); ires = pRf; end
       if ( pRf > (1.d+5)*ires )  
          disp('divergence'); V = V(:,1:jp); Z = []; 
          return;
       end
                       
       if ( pRf < tol || j == m ) 
          [uY,sY] = svd(Y); [sY,id] = sort(diag(sY));
          sY = flipud(sY); uY = uY(:,id(end:-1:1)); 
          is = sum(abs(sY)>tol_trunc);  
       
          VY0 = uY(:,1:is)*diag(sqrt(sY(1:is))); 
          Z = V(:,1:jp)*VY0; rg = rank(Z); 
       
          V = V(:,1:jp); tmpf = cputime-t0;
          %fprintf('%3.0f %4.2e %4.2e %3.0f\n',j,pRf,tmpf,rg);
          if choix=='c'
          fprintf('EBA-CLRL - Iter :  %3.0f - Residual norm :  %4.2e & - Time : %4.2e \n ',j,pRf,tmpf);
          else
          fprintf('EBA-DLRL - Iter :  %3.0f - Residual norm :  %4.2e & - Time : %4.2e \n',j,pRf,tmpf);
          end
          %XX = Z*Z'; 
          %if (choix == 'c'); nRfz = norm(A*XX+XX*B+E*F'); end;
          %if (choix == 'd'); nRfz = norm(A*XX*B-XX+E*F'); end;
          %fprintf('%3.0f %4.2e %4.2e %4.2e %3.0f\n',j,pRf,nRfz,tmpf,rg);
          return;
       end
       
    end 

end