function [Z,Y,V,pres,tmp] = MBA1_lrlyap_BICG(A,B,m_max,tol,period,choix)
%
%  [Z,Y,V,pres,tmp] = MBA1_lrlyap_BICG(A,B,m_max,tol,period,choix)
%  allows solving:
%
%  the continuous Lyapunov equation    A*X + X*A^T + B*B^T = 0
%             or
%  the discrete Lyapunov equation      A*X*A^T - X + B*B^T = 0
%  (also called the symmetric Stein equation)
%
%  using the BLOCK ARNOLDI process applied to (A, A^(-1)*B).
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
%      V      : Krylov basis built by the Block Arnoldi
%               process applied to (A, A^(-1)*B).
%      pres   : Stores the residual norm at each period.
%      tmp    : Stores the CPU time at each period.
%
%  Note: The approximate solution of the problem is given by X = V*Y*V'
%
%  In this variant, an iterative method (BICGSTAB) is used to solve the
%  linear systems instead of LU decomposition.

t0 = cputime; tol_trunc = 1.e-12; ires = 1; r = size(B,2); r_1 = 1:r;
m = m_max; H = zeros((m+1)*r,m*r); rhs = zeros(m*r); r_2 = 1:2*r; 
pres = []; tmp = []; %nres=[];

%[La,Ua] = lu(A); iB = Ua\(La\B); 
 tol_gm = 1.e-9; maxit_gm = 500;
%[LL,UU] = ilu(A);
for i = 1:r
    [iB(:,i),~] = bicgstab(A,B(:,i),tol_gm,maxit_gm);%,LL,UU);
end 
if ( r ~= 1 )
   [V(:,r_1),beta] = qr(iB,0); 
else
   beta = norm(iB); V = iB/beta;  
end

for j = 1:m   
    jm1r = (j-1)*r; jr = j*r; jp1r = (j+1)*r; r_j = jm1r+1:jr; jr_1 = 1:jr;
    VV = A*V(:,r_j); 
    for i = 1:j
        im1r = (i-1)*r; ir = i*r; r_i = im1r+1:ir;
        H(r_i,r_j) = V(:,r_i)'*VV; VV = VV - V(:,r_i)*H(r_i,r_j);  
    end
    r_j1 = jr+1:jp1r;
    if ( r ~= 1 )
        [V(:,r_j1),H(r_j1,r_j)] = qr(VV,0); 
    else
       H(j+1,j) = norm(VV); V(:,j+1) = VV/H(j+1,j); 
    end 
         
    if ( rem(j,period) == 0 )
       if (j == 1) 
          Btilde = H(r_1,r_1)*beta;
          rhs(r_1,r_1) = Btilde*Btilde';
       else
          Btilde = H(r_2,r_1)*beta;
          rhs(r_2,r_2) = Btilde*Btilde';
       end
                   
       if (choix == 'c')
           Y = lyap2(H(jr_1,jr_1),-rhs(jr_1,jr_1)); 
           pRa = H(r_j1,r_j)*Y(r_j,:); 
           if (j==1)
               pRa = H(r_j1,r_j)*Y; 
           end
           pRf = sqrt(2)*norm(pRa,'fro'); 
           pres = [pres, pRf]; tmp =[tmp cputime-t0];
           %X = V(:,jr_1)*Y*V(:,jr_1)'; R = A*X+X*A'+B*B';
           %nRfy = norm(R,'fro'); %nres = [nres, nRfy]; %nR2 = norm(R); 
       end
       
       if (choix == 'd')           
          Y = dlyap(H(jr_1,jr_1),-rhs(jr_1,jr_1));  
          pRab = H(jr_1,jr_1)*Y(:,r_j)*H(r_j1,r_j)';
          pRba = H(r_j1,r_j)*Y(r_j,:)*H(jr_1,jr_1)';
          pRc  = H(r_j1,r_j)*Y(r_j,r_j)*H(r_j1,r_j)';
          pRf = norm(pRab,'fro')^2+norm(pRba,'fro')^2+norm(pRc,'fro')^2; 
          pRf = sqrt(pRf); pres = [pres, pRf]; tmp =[tmp cputime-t0];
          %X = V(:,jr_1)*Y*V(:,jr_1)'; R = A*X*A'-X+B*B';
          %nRfy = norm(R,'fro'); %nres = [nres, nRfy];
       end
       
       %fprintf('%3.0f %4.2e\n',j,pRfy);
       %fprintf('%3.0f %4.2e %4.2e\n',j,pRf,nRfy);

       if (j == 1); ires = pRf; end % pour arrêter en cas de divergence
       if ( pRf > (1.d+5)*ires )  
          disp('divergence'); V = V(:,jr_1); Z = []; 
          return;
       end
       
      if ( pRf < tol || j == m )           
         [uY,sY] = svd(Y); [sY,id] = sort(diag(sY));
         sY = flipud(sY); uY = uY(:,id(end:-1:1));
         is = sum(abs(sY)>tol_trunc);  
       
         VY0 = uY(:,1:is)*diag(sqrt(sY(1:is))); 
         Z = V(:,jr_1)*VY0; rg = rank(Z); 
     
         V = V(:,jr_1); tmpf = cputime-t0;
         %fprintf('%3.0f %4.2e %4.2e %3.0f\n',j,pRf,tmpf,rg);
          if choix=='c'
          fprintf('MBA^{(1)}-CLRL - Iter :  %3.0f - Residual norm :  %4.2e & - Time : %4.2e \n ',j,pRf,tmpf);
          else
          fprintf('MBA^{(1)}-DLRL - Iter :  %3.0f - Residual norm :  %4.2e & - Time : %4.2e \n',j,pRf,tmpf);
          end
        XX = Z*Z'; 
        if (choix == 'c'); nRfz = norm(A*XX+XX*A'-B*B'); end;
        if (choix == 'd'); nRfz = norm(A*XX*A'+XX-B*B'); end;
%         fprintf('%3.0f %4.2e %4.2e %4.2e %3.0f\n',j,pRf,nRfz,tmpf,rg);
        return;
      end
      
    end
    
end