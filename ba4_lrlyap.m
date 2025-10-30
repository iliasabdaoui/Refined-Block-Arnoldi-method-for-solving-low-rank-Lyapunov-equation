function [Z,Y,V,pres,tmp] = ba4_lrlyap(A,B,m_max,tol,period,choix)

%

t0 = cputime; tol_trunc = 1.e-12; ires = 1; r = size(B,2); r_1 = 1:r;
m = m_max; H = zeros((m+1)*r,m*r); pres = []; tmp = []; rhs = zeros(m*r); 

if ( r ~= 1 )
   [V(:,r_1),beta] = qr(B,0);  
else
   beta = norm(B); V = B/beta;  
end

for j = 1:m
    jm1r = (j-1)*r; jr = j*r; jp1r = (j+1)*r; r_j = jm1r+1:jr; 
    VV = A*V(:,r_j); jr_1 = 1:jr; 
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
        
       rhs(1:r,1:r) = beta*beta';
       
       if (choix == 'c')
          Y = lyap2(H(jr_1,jr_1),-rhs(jr_1,jr_1)); 
          pRa = H(r_j1,r_j)*Y(r_j,:);
          pRf = sqrt(2)*norm(pRa,'fro');  
          pres = [pres pRf]; tmp = [tmp, cputime-t0];
%           X = V(:,1:jr)*Y*V(:,1:jr)'; R = A*X+X*A'+B*B';  
%           nRfy = norm(R,'fro'); %nres = [nres, nRfy]; 
       end
       
       if (choix == 'd')           
          Y = dlyap(full(H(1:jr,1:jr)),-rhs(jr_1,jr_1));          
          ind_l = jr+1:jp1r; ind_c = jm1r+1:jr; 
          pRab = H(jr_1,jr_1)*Y(:,ind_c)*H(ind_l,ind_c)';
          pRba = H(ind_l,ind_c)*Y(ind_c,:)*H(jr_1,jr_1)';
          pRc  = H(ind_l,ind_c)*Y(ind_c,ind_c)*H(ind_l,ind_c)';
          pRf = norm(pRab,'fro')^2+norm(pRba,'fro')^2+norm(pRc,'fro')^2; 
          pRf = sqrt(pRf); pres = [pres pRf]; tmp = [tmp, cputime-t0];
%           X = V(:,jr_1)*Y*V(:,jr_1)'; R = A*X*A'-X+B*B';
%           nRfy = norm(R,'fro'); %nres = [nres, nRfy];
        end
       
       %fprintf('%3.0f %4.2e\n',j,pRfy);
%       fprintf('%3.0f %4.2e %4.2e\n',j,pRf,nRfy);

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
          fprintf('BA-CLRL  - Iter :  %3.0f - Residual norm :  %4.2e & - Time : %4.2e \n  ',j,pRf,tmpf);
          else
          fprintf('BA-DLRL  - Iter :  %3.0f - Residual norm :  %4.2e & - Time : %4.2e \n ',j,pRf,tmpf);
          end
          %XX = Z*Z'; 
          %if (choix == 'c'); nRfz = norm(A*XX+XX*A'+B*B'); end;
          %if (choix == 'd'); nRfz = norm(A*XX*A'-XX+B*B'); end;
          %fprintf('%3.0f %4.2e %4.2e %4.2e %3.0f\n',j,pRf,nRfz,tmpf,rg);
          return;
       end

    end
    
end