function [Br] = GetJumpOperator(numpartition,node_remaining,node_remaining_part)

max = 0;

for n=1:numpartition
    
    n_r = nonzeros(unique(node_remaining(:,1)));
    
    if(size(n_r,1) > max)
      max = size(n_r,1);
    end
    
end

neg =  ones(max,1);

for n=1:numpartition
    
     n_r = nonzeros(unique(node_remaining(:,1)));
     
              
    n_r_p = unique(node_remaining_part(any(node_remaining_part(:,1,n),2),:,n));
    
    
    for i=1:size(n_r,1)
        
       for j=1:size(n_r_p,1)
            
            r_nr = find(n_r_p(j) == n_r(i));
            
                   if(any(r_nr))
                    
                        if(neg(i) ~= -1)
                             Br(i,j,n) = -1;
                             neg(i) = -1;
                             r_nr = 0;
                        else
                                Br(i,j,n) = 1;
                                r_nr = 0;
                        end
                
                    else
                       Br(i,j,n) = 0; 
                    end
                
        end
        
        
    end
    
       
end

sum = zeros(max,1);

for n=1:numpartition
    
    n_r = nonzeros(unique(node_remaining(:,1)));
    
    n_r_p = unique(node_remaining_part(any(node_remaining_part(:,1,n),2),:,n));
       
    sum = sum + Br(1:size(n_r,1),1:size(n_r_p,1),n)*n_r_p;
    
end

if(any(sum)~=0)
    disp("error");
end

end