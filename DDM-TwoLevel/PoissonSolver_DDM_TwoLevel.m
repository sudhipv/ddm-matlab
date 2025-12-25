%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Domain Decomposition PCGM- Poisson Problem %
% Two level Preconditioner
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
% 9) R_c,R_r - Restriction matrix from interface subdomain to subdomain corner and remaining
% nodes
% 10) Bc -  Restriction operator from corner global to corner sub domain
% 11) node_gamma_OG,node_interior_OG,node_corner_OG,node_remaining_OG -
% Original node numbers of interior, interface, corner and remaining by
% parts


clear;
delete *.mat  % Command deletes all files in folder with .mat extension

[p_f,e_f,t_f,GLnode,npart,point_exact,triangle_exact,node_gamma,node_interior,...
 node_interfacewhole,node_remainingwhole,R,D,node_corner,node_remaining,node_c,...
 node_r,Rc,Rr,Bc,node_gamma_OG,node_interior_OG,node_corner_OG,node_remaining_OG] = ExtractGmshPart_puff('square.msh');

% Check for interface and interior decomposing

node_g1 = sort(vertcat(node_interfacewhole,nonzeros(unique(node_remainingwhole))));
node_g2 = nonzeros(unique(GLnode));

if(any(node_g1-node_g2))
    disp("error")
end

%..............%

S_global = 0;

G_global = 0;

U = zeros(size(nonzeros(unique(GLnode)),1),1);

%............................
% Defining global coefficient matrix for detailed study of sparsity
% structure. Doesn't effect or used in DDM code
nn_total = size(U,1);

global K_global 
global K_global_DD
% Indexing variable for assembly matrix i-initial and e end
global K_ii
global K_ie

K_ii = 0;
K_ie = 0;
K_global = zeros(nn_total,nn_total);
K_global_DD = zeros(nn_total,nn_total);
%.........................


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

G_local = b(n_gamma) - (A(n_gamma,n_interior) * inv(A(n_interior,n_interior)) * b(n_interior));

G_global = G_global + R(1:size(n_gamma,1),:,i)' * G_local;

Aname = sprintf('A_%d.mat',i);
bname = sprintf('b_%d.mat',i);
save(Aname,'A');
save(bname,'b');

%.................
% Function to assemble global matrix for studying sparsity
% Doesn't effect or inflence DDM code
n_g_OG = unique(node_gamma_OG(any(node_gamma_OG(:,1,i),2),:,i));
n_i_OG = unique(node_interior_OG(any(node_interior_OG(:,1,i),2),:,i));
AssembleForSparse(A,n_gamma,n_interior,n_g_OG,n_i_OG,nn_total)
%.............

end

U_gamma_o = zeros(length(node_interfacewhole),1);

r_gamma_o = G_global;

tolc = 1*10^(-6)

Z_o = GetPreconditionedTwolevelNeumann(npart,node_c,node_r,...
node_corner,node_gamma,node_interior,r_gamma_o,Rc,Rr,Bc,R,D,tolc);

P_o = Z_o;

rho_o = r_gamma_o' * Z_o;

n = length(G_global);

U_gamma(:,:,1) = U_gamma_o;
P(:,:,1) = P_o;
rho(1) = rho_o;
Z(:,:,1) = Z_o;
r_gamma(:,:,1) = r_gamma_o;
iter = zeros(n,1);
nres = zeros(n,1);

for j = 1:n
    
   sprintf('PCGM Iteration %d',j);
   iter(j) = j;
   
   Q(:,:,j) = GetMatrixVectorProduct(npart,node_gamma,node_interior,R,P(:,:,j)); 
    
   rho_temp(j) = P(:,:,j)' * Q(:,:,j);
   
   alpha(j) = rho(j)/rho_temp(j);
   
   U_gamma(:,:,j+1) = U_gamma(:,:,j)+alpha(j)*P(:,:,j);
   
   r_gamma(:,:,j+1) = r_gamma(:,:,j) - alpha(j)*Q(:,:,j);
   
   Z(:,:,j+1) = GetPreconditionedTwolevelNeumann(npart,node_c,node_r,...
         node_corner,node_gamma,node_interior,r_gamma(:,:,j+1),Rc,Rr,Bc,R,D,tolc);
  
  rho(j+1) = r_gamma(:,:,j+1)' * Z(:,:,j+1);
  
  beta(j) = rho(j+1)/rho(j);
    
  P(:,:,j+1) = Z(:,:,j+1) + beta(j)*P(:,:,j);  
  
  nres(j) = norm(r_gamma(:,:,j+1))/norm(r_gamma(:,:,1));
  
  if(norm(r_gamma(:,:,j+1))/norm(r_gamma(:,:,1)) < 10^(-8))
    break;
  end
  
        
end

U_gamma =  U_gamma(:,:,j+1);

node_global = nonzeros(unique(GLnode));

for nr = 1:size(node_interfacewhole,1)
 U(node_global(node_interfacewhole(nr),:)) = U_gamma(nr);
end


% Constructing the A and b Matrices after getting interface solution. Can
% be avoided by saving them and reloading at this stage.

for j=1:npart
  
    
p = p_f(any(p_f(:,1,j),2),2:3,j)';
e = e_f(:,:,j)';
t = t_f(any(t_f(:,1:3,j),2),:,j)';

n_gamma = unique(node_gamma(any(node_gamma(:,1,j),2),:,j));
n_interior = unique(node_interior(any(node_interior(:,1,j),2),:,j));

% Retrieving saved sub-domain matrices

Aname = sprintf('A_%d.mat',j);
bname = sprintf('b_%d.mat',j);
fileA = matfile(Aname);
fileb = matfile(bname);
A = fileA.A;
b = fileb.b;


U_interior  = A(n_interior,n_interior)\(b(n_interior) - (A(n_interior,n_gamma) * R(1:size(n_gamma,1),:,j) * U_gamma));

for ni = 1:size(n_interior,1)
 U(GLnode(n_interior(ni),:,j)) = U_interior(ni);
end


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
