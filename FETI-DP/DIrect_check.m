%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Poisson Problem %
% FETI-DP- Direct for checking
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
 node_r,node_interior_part,node_remaining_part,node_corner_part,Rc,Rr,Bc,Br,Rrr,Dr] = ExtractGmshPart_puff('squarepart10.msh');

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

F_cr = 0;
F_rc = 0;
F_rr = 0;
F_cc = 0;
d_r_global = 0;
d_c_global = 0;

for i=1:npart

n_c = unique(node_c(any(node_c(:,1,i),2),:,i));
n_r = unique(node_r(any(node_r(:,1,i),2),:,i));
n_i = unique(node_interior(any(node_interior(:,1,i),2),:,i));

sr = size(n_r,1);
sc = size(n_c,1);
% Retrieving saved sub-domain matrices

Aname = sprintf('A_%d.mat',i);
bname = sprintf('b_%d.mat',i);
fileA = matfile(Aname);
fileb = matfile(bname);
A = fileA.A;
b = fileb.b;

s_rr = A(n_r,n_r) - (A(n_r,n_i) * inv(A(n_i,n_i)) * A(n_i,n_r));

s_rc = A(n_r,n_c) - (A(n_r,n_i) * inv(A(n_i,n_i)) * A(n_i,n_c));

s_cr = A(n_c,n_r) - (A(n_c,n_i) * inv(A(n_i,n_i)) * A(n_i,n_r));

s_cc = A(n_c,n_c) - (A(n_c,n_i) * inv(A(n_i,n_i)) * A(n_i,n_c));

G_r = b(n_r) - (A(n_r,n_i) * inv(A(n_i,n_i)) * b(n_i));

G_c = b(n_c) - (A(n_c,n_i) * inv(A(n_i,n_i)) * b(n_i));


d_c_local =  Bc(1:sc,:,i)' * (G_c - (s_cr * inv(s_rr)*G_r));

d_c_global = d_c_global + d_c_local;


d_r_local =  Br(:,1:sr,i) * (inv(s_rr) * G_r);

d_r_global = d_r_global + d_r_local;


Fcc_local = s_cc -(s_cr * inv(s_rr) * s_rc);

F_cc = F_cc + Bc(1:sc,:,i)' * Fcc_local * Bc(1:sc,:,i);


Fcr_local = Bc(1:sc,:,i)'*(s_cr* inv(s_rr)* Br(:,1:sr,i)');

F_cr = F_cr + Fcr_local;


Frc_local = Br(:,1:sr,i)*inv(s_rr)*(s_rc* Bc(1:sc,:,i));

F_rc = F_rc + Frc_local;


Frr_local = Br(:,1:sr,i)*inv(s_rr)*Br(:,1:sr,i)';

F_rr = F_rr + Frr_local;

end

Lambda_b = d_r_global - F_rc * inv(F_cc) * d_c_global;

Lambda_A = F_rr + F_rc * inv(F_cc) * F_cr;

lambda = Lambda_A\Lambda_b

Uc_b = d_c_global + F_cr * lambda;

Uc_A = F_cc;

Uc = Uc_A\Uc_b


for i=1:npart

n_c = unique(node_c(any(node_c(:,1,i),2),:,i));
n_r = unique(node_r(any(node_r(:,1,i),2),:,i));
n_i = unique(node_interior(any(node_interior(:,1,i),2),:,i));

sr = size(n_r,1);
sc = size(n_c,1);
si = size(n_i,1);
% Retrieving saved sub-domain matrices

Aname = sprintf('A_%d.mat',i);
bname = sprintf('b_%d.mat',i);
fileA = matfile(Aname);
fileb = matfile(bname);
A = fileA.A;
b = fileb.b;

s_rr = A(n_r,n_r) - (A(n_r,n_i) * inv(A(n_i,n_i)) * A(n_i,n_r));

F_i_local = b(n_i) - A(n_i,n_c)*Bc(1:sc,:,i)*Uc;

F_r_local = b(n_r) - (A(n_r,n_c)*Bc(1:sc,:,i)*Uc) - (Br(:,1:sr,i)' * lambda);

Fir = [F_i_local;F_r_local];

v1 = (F_r_local - (A(n_r,n_i)*inv(A(n_i,n_i)) * F_i_local));

Ur(1:sr,:,i) = inv(s_rr)*v1;

v2 = (F_i_local - (A(n_i,n_r)*Ur(1:sr,1,i)));

Ui(1:si,:,i) = inv(A(n_i,n_i))*v2;

end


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



