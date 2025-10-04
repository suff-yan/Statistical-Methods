data = dlmread('XYZ.txt');
x=data(:,1);
y=data(:,2);
z=data(:,3);
n=length(z);
plane=[x,y,ones(n,1)];
para=(plane' *plane)\(plane' *z);
a=para(1);
b=para(2);
c=para(3);

fprintf('Predicted plane: z = %.4f x + %.4f y + %.4f\n',a,b,c);
res=z-plane*para;
sig_h=sum(res.^2)/(n-3);
fprintf('Predicted noise variance: %.6f\n',sig_h);



