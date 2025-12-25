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
% 9) R_c,R_r - Restriction matrix from interface global to corner and remaining
% nodes
% 10) Bc -  Restriction operator from corner global to corner domain
% 11) node_gamma_OG,node_interior_OG,node_corner_OG,node_remaining_OG -
% Original node numbers of interior, interface, corner and remaining by
% parts


clear;
delete *.mat  % Command deletes all files in folder with .mat extension

[p_f,e_f,t_f,GLnode,npart,point_exact,triangle_exact,node_gamma,node_interior,...
 node_interfacewhole,node_remainingwhole,R,D,node_corner,node_remaining,node_c,...
 node_r,Rc,Rr,Bc,node_gamma_OG,node_interior_OG,node_corner_OG,node_remaining_OG]...
  = ExtractGmshPart_puff('mymeshpart4.msh');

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


figure(1)
spy(K_global)

figure(2)
spy(K_global_DD)


