function [Z,Y,V,pres,tmp] = mod_ba4_lrlyapBICG(A,B,m_max,tol,period,choix)
%
%  [Z,Y,V,pres] = mod_ba4_lrlyap(A,B,m_max,tol,period,choix)
%  permet de resoudre :
%
%  l'equation de Lyapunov continue  A*X+X*A^T+B*B^T = 0
%             ou
%  l'equation de Lyapunov discrete  A*X*A^T-X+B*B^T = 0 
%  (dite aussi equation de Stein symetrique)
%
%  par utilisation du processus BLOCK ARNOLDI applique a (A,A^(-1)*B).
%
%  En entree :  A      : Matrice (n,n).
%               B      : Matrice (n,r).
%               m_max  : dimension maximale de l'espace de Krylov.
%               tol    : Precision souhaitee.
%               period : Pas pour le test de convergence.
%               choix  : 'c' pour le cas continu,'d' pour le cas discret.
%
% En sortie     Z      : Decomposition de la solution X, i.e. X = Z*Z^T.
%               Y      : La solution du probleme reduit.
%               V      : Base de Krylov construite par le processus 
%                        block Arnoldi applique a (A,A^(-1)*B).
%               pres   : memorise la norme du residu a chaque periode.
%               tmp    : memorise le temps CPU a chaque periode.
% 
% NB: La solution approchee du probleme est donnee par X = V*Y*V'                       
%
% Auteur                : M. HEYOUNI.
% Derniere modification : 06/12/15.
%
% Dans cette variante, une methode iterative est utilise pour resoudre les
% systemes lineaires au lieu de la decomposition LU
%

t0 = cputime; tol_trunc = 1.e-12; ires = 1; r = size(B,2); r_1 = 1:r;
m = m_max; H = zeros((m+1)*r,m*r); rhs = zeros(m*r); r_2 = 1:2*r; 
pres = []; tmp = []; %nres=[];

[La,Ua] = lu(A); iB = Ua\(La\B); 
 tol_gm = 1.e-9; maxit_gm = 500;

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
          fprintf('&MBA^{(1)}-DLRL - Iter :  %3.0f - Residual norm :  %4.2e & - Time : %4.2e \n',j,pRf,tmpf);
          end
        XX = Z*Z'; 
        if (choix == 'c'); nRfz = norm(A*XX+XX*A'-B*B'); end;
        if (choix == 'd'); nRfz = norm(A*XX*A'+XX-B*B'); end;
%         fprintf('%3.0f %4.2e %4.2e %4.2e %3.0f\n',j,pRf,nRfz,tmpf,rg);
        return;
      end
      
    end
    
end