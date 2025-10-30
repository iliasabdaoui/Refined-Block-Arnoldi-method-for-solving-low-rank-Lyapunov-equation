 
clear all, format short e;
warning('off', 'all');


n = 100;
D_n = sprandsym(n, 0.5);       % 1% sparse symmetric random entries
A = spdiags((1:n)', 0, n, n) + D_n;



 n = length(A);

m_max = 350; per =1; tol = 1.d-10; choix = 'c'; % 'c';
 r = 2; B = rand(n,r); tol = tol*norm(B)^2;

t0 = cputime;
[Zeb,~,~,peb,tmeb] = EBA_lrlyap_BICG(A,B,m_max,tol,per,'c');
[Zebd,~,~,peb1d,tmebd] = EBA_lrlyap_BICG(A,B,m_max,tol,per,'d');


teb = cputime-t0; nZ = length(Zeb);




t0 = cputime;
[Zb1,~,~,pb1,tmpb1] = MBA1_lrlyap_BICG(A,B,m_max,tol,per,'c');
[Zb1d,~,~,pb1d,tmpb1d] = MBA1_lrlyap_BICG(A,B,m_max,tol,per,'d');


tb1 = cputime-t0; 


t0 = cputime;
[Zb2,~,~,pb2,tmpb2] = MBA2_lrlyap_BICG(A,B,m_max,tol,per,'c');
[Zb2d,~,~,pb2d,tmpb2d] = MBA2_lrlyap_BICG(A,B,m_max,tol,per,'d');


tb2 = cputime-t0; 

t0 = cputime;
[Zb0,~,~,pb0,tmpb0] = ba4_lrlyap(A,B,m_max,tol,per,'c');
[Zb0d,~,~,pb0d,tmpb0d] = ba4_lrlyap(A,B,m_max,tol,per,'d');

tb0 = cputime-t0; nZ = length(Zb0);
% disp('**************************')
% disp('* BlOCK : Extended block *')
% disp('**************************')



lpb0 = length(pb0); xb0 = 1:per:per*lpb0; lgb0 = log10(pb0);
lpb1 = length(pb1); xb1 = 1:per:per*lpb1; lgb1 = log10(pb1);
lpb2 = length(pb2); xb2 = 1:per:per*lpb2; lgb2 = log10(pb2);
lpeb = length(peb); xeb = 1:per:per*lpeb; lgeb = log10(peb);

subplot(1,1,1), 
%plot(xb0,lgb0,'r-',xb1,lgb1,'b-.',xb2,lgb2,'g--',XB,LGB,'m:');
plot(xb0,lgb0,'k:',xb1,lgb1,'b-',xb2,lgb2,'g--',xeb,lgeb,'r-');
%plot(xb1,lgb1,'b-.',xb2,lgb2,'g--');
%legend('DCBA','DMBA1','DMBA2','DEBA');
legend('BA-CLRL','MBA^{(1)}-CLRL','MBA^{(2)}-CLRL','EBA-CLRL');
xlabel('Nombre d iterations'); ylabel('log10 de la norme du residu');
%title(strcat('A=',MatrixA,', n= ',int2str(n),', r=',int2str(r)));
 title(strcat(' n= ',int2str(n),', r=',int2str(r)));
