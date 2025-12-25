function AssembleForSparse(A,n_gamma,n_interior,n_g_OG,n_i_OG,nn_total)
%UNTITLED6 Assemble Full Matrix
%   For detailed study of sparsity pattern created 
%   block structure with each block having interior, and interface together

global K_global
global K_global_DD
global K_ii
global K_ie

ng = size(n_gamma,1);
ni = size(n_interior,1);

K_ii =K_ii + 1;
K_ie =K_ii + ni -1;
K_gi = nn_total - ng + 1;
K_ge = nn_total;


% ......Simple Finite Element Assembly........ 
K_global(n_i_OG,n_i_OG) = A(n_interior,n_interior);
K_global(n_i_OG,n_g_OG) = A(n_interior,n_gamma);
K_global(n_g_OG,n_i_OG) = A(n_gamma,n_interior);
K_global(n_g_OG,n_g_OG) = A(n_gamma,n_gamma);
%...................................


%.....Domain Decomposition Assembly .........

K_global_DD(K_ii:K_ie,K_ii:K_ie) = A(n_interior,n_interior);
K_global_DD(K_ii:K_ie,K_gi:K_ge) = A(n_interior,n_gamma);
K_global_DD(K_gi:K_ge,K_ii:K_ie) = A(n_gamma,n_interior);
% The interface nodes have to arranged properly and added to corresponding
% nodes but since it doesn't make much difference to the sparsity not
% changing now
K_global_DD(K_gi:K_ge,K_gi:K_ge) = K_global_DD(K_gi:K_ge,K_gi:K_ge) + A(n_gamma,n_gamma);

K_ii = K_ie;
%...................


end

