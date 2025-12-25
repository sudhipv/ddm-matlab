%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Domain Decomposition PCGM- Poisson Problem %
% FETI-DP
% Sudhi Sharma P V %

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%GmeshExtractor
% Given the file name, 
% 1)(p_f,e_f,t_f)- extracted points, edges, and triangles for different domains. 
% 2) GLnode - Global nodes by partition
% 3) npart - Number of partitions
% 4) point_exact, triangle_exact - Used for plotting exact solutions through PDE Surf
% 5) node_gamma, node_interior - Boundary and interior nodes by partition -"RENAMED"
% 6) node_interfacewhole, node_remainingwhole - Full Interface nodes for domain...remaining
% nodes for the whole domain by partition- "NOT RENAMED"
% 7) node_corner,node_remaining -  Coarse Grid nodes "NOT RENAMED"
% 8) node_c,node_r - Coarse Grid nodes "RENAMED"
% 9) R_c,R_r - Restriction matrix from interface subdomain to corner and remaining
% nodes
% 10) Bc -  Restriction operator from corner global to corner domain
% 11) Br -  Jump operator from interface remaining global to ( +- )interface
% remaining subdomain ??
% 12) R_rr - Restriction matrix from interface global to remaining nodes


clear;
delete *.mat  % Command deletes all files in folder with .mat extension

[p_f,e_f,t_f,GLnode,npart,point_exact,triangle_exact,node_gamma,node_interior,...
 node_interfacewhole,node_remainingwhole,R,D,node_corner,node_remaining,node_c,...
 node_r,node_interior_part,node_remaining_part,node_corner_part,Rc,Rr,Bc,Br,Rrr,Dr]... 
= ExtractGmshPart_puff('square2_part4.msh');

% Check for interface and interior decomposing

node_g1 = sort(vertcat(node_interfacewhole,nonzeros(unique(node_remainingwhole))));
node_g2 = nonzeros(unique(GLnode));

if(any(node_g1-node_g2))
    disp("error")
end

%..............%

U = zeros(size(nonzeros(unique(GLnode)),1),1);

for i=1:npart


p = p_f(any(p_f(:,1,i),2),2:3,i)';
e = e_f(:,:,i)';
t = t_f(any(t_f(:,1:3,i),2),:,i)';

n_gamma = unique(node_gamma(any(node_gamma(:,1,i),2),:,i));
n_interior = unique(node_interior(any(node_interior(:,1,i),2),:,i));

% Assemble matrix
A = AssembleMatrix(p, e, t, 'Poisson', [], 0);

% Assemble vector
b = AssembleVector(p, e, t, 'Poisson', [], 0);

Aname = sprintf('A_%d.mat',i);
bname = sprintf('b_%d.mat',i);
save(Aname,'A');
save(bname,'b');

end

lambda_0 = zeros(length(node_remaining),1);

[r_gamma_o] = GetResidue_FETIDP(npart,node_c,node_r,node_corner,...
node_interior,Bc,Br);

Z_o = GetPreconditioner_FETIDP(npart,r_gamma_o,node_r,node_interior,Br,Dr);

P_o = Z_o;

rho_o = r_gamma_o' * Z_o;

n = length(r_gamma_o);

lambda(:,:,1) = lambda_0;
P(:,:,1) = P_o;
rho(1) = rho_o;
Z(:,:,1) = Z_o;
r_gamma(:,:,1) = r_gamma_o;
iter = zeros(n,1);
nres = zeros(n,1);

for j = 1:n
    
   sprintf('PCGM Iteration %d',j);
   iter(j) = j;
   
   Q(:,:,j) = GetMatrixVectorProductFETIDP(npart,node_c,node_r,...
   node_corner,node_interior,Bc,Br,P(:,:,j)); 
    
   rho_temp(j) = P(:,:,j)' * Q(:,:,j);
   
   alpha(j) = rho(j)/rho_temp(j);
   
   lambda(:,:,j+1) = lambda(:,:,j)+alpha(j)*P(:,:,j);
   
   r_gamma(:,:,j+1) = r_gamma(:,:,j) - alpha(j)*Q(:,:,j);
   
   Z(:,:,j+1) = GetPreconditioner_FETIDP(npart,r_gamma(:,:,j+1),node_r,node_interior,Br,Dr);
   
  rho(j+1) = r_gamma(:,:,j+1)' * Z(:,:,j+1);
  
  beta(j) = rho(j+1)/rho(j);
    
  P(:,:,j+1) = Z(:,:,j+1) + beta(j)*P(:,:,j);  
  
  nres(j) = norm(r_gamma(:,:,j+1))/norm(r_gamma(:,:,1));
  
  if(norm(r_gamma(:,:,j+1))/norm(r_gamma(:,:,1)) < 10^(-5))
    break;
  end
  
        
end

lambda =  lambda(:,:,j+1);

%%%%%%%%%%%%%%%%%%%%%%%%%

[Uc] = GetGlobalCornerNode(npart,node_c,node_r,node_corner,...
node_interior,Bc,Br,lambda);

[Ur,Ui] =  GetGlobalRemainingNode(npart,node_c,node_r,...
node_interior,Bc,Br,lambda,Uc);

for j=1:npart
    
n_interior = unique(node_interior_part(any(node_interior_part(:,1,j),2),:,j)); % Renamed Parts
n_remaining = unique(node_remaining_part(any(node_remaining_part(:,1,j),2),:,j)); % Renamed Parts

for ni = 1:size(n_interior,1)
 U(n_interior(ni)) = Ui(ni,:,j);
end

for nr = 1:size(n_remaining,1)
 U(n_remaining(nr)) = Ur(nr,:,j);
end

end

n_corner = nonzeros(unique(node_corner_part));
for nc = 1:size(n_corner,1)
 U(n_corner(nc)) = Uc(nc);
end

% Compute exact solution
u = zeros(size(U));
for i = 1:size(point_exact,2)
  x = point_exact(:,i);
  u(i) = sin(pi*x(1)) * sin(2*pi*x(2));
end

% Compute the error
error = U - u;
enorm = max(abs(error));
disp(['Maximum norm error: ' num2str(enorm)])

% Plot solution, exact solution, and error
figure(1); clf
pdesurf(point_exact,triangle_exact,U)
shading faceted
title('Computed solution')

figure(2); clf
pdesurf(point_exact,triangle_exact,u);
shading faceted
title('Exact solution')

figure(3); clf
pdesurf(point_exact,triangle_exact,error)
shading faceted
title('Error')

iter2L = nonzeros(iter);
nres2L = nonzeros(nres);
save('2Level','iter2L','nres2L');

figure(4)
title('Residue Vs Number of Iterations')
plot(iter2L,nres2L)
xlabel('Number of iterations')
ylabel('Normalised residue')
