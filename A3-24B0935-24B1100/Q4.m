im1 =double(imread('T1.jpg'));
im2 =double(imread('T2.jpg'));
if size(im1,3)==1 && size(im2,3)==1
    tx_range=-10:1:10;
    bin_width=10;
    bins = 0:bin_width:256;
    no_bins=length(bins)-1;
    
    %first case
    rhos=zeros(size(tx_range));
    qmis=zeros(size(tx_range));
    mis=zeros(size(tx_range));

    for k=1:length(tx_range)
        tx=tx_range(k);
        new_im2=nan(size(im2));
        if (tx>=0)
            new_im2(:,1:end-tx)=im2(:,tx+1:end);
        else
            new_im2(:,1-tx:end)=im2(:,1:end+tx);
        end
        valids=~isnan(new_im2);
        im1_comp=im1(valids);
        im2_comp=new_im2(valids);
        rhos(k)=corr(im1_comp(:),im2_comp(:));
        joint_hist=zeros(no_bins,no_bins);
        for n=1:length(im1_comp)
            p1=floor(im1_comp(n)/bin_width)+1;
            p2=floor(im2_comp(n)/bin_width)+1;
            if (p1>=1 && p1<=no_bins) && (p2>=1 && p2<=no_bins)
                joint_hist(p1,p2)=joint_hist(p1,p2)+1;
            end
        end
        joint_pmf=joint_hist/sum(joint_hist(:));
        p_im1=sum(joint_pmf,2);
        p_im2=sum(joint_pmf,1);
        qmis(k)=sum(sum((joint_pmf-p_im1*p_im2).^2));
        mi=0;
        for i=1:no_bins
            for j=1:no_bins
                if joint_pmf(i,j)>0 && p_im1(i)>0 && p_im2(j) > 0
                    mi=mi+joint_pmf(i,j)*log(joint_pmf(i,j)/(p_im1(i)*p_im2(j)));
                end
            end
        end
        mis(k)=mi;
    end
    
    figure;
    imagesc(no_bins, no_bins, joint_hist);  
    axis xy;  
    xlabel('I1 intensity bins');  
    ylabel('I2 intensity bins');  
    title('Joint Histogram - case 1');
    colorbar;


    figure;
    subplot(3,1,1);
    plot(tx_range,rhos,'-o');
    xlabel('tx');
    ylabel('\rho');
    title('Correlation vs tx');

    subplot(3,1,2);
    plot(tx_range, qmis, '-o');
    xlabel('tx');
    ylabel('QMI');
    title('Quadratic Mutual Information vs tx');

    subplot(3,1,3);
    plot(tx_range, mis, '-o');
    xlabel('tx');
    ylabel('MI');
    title('Mutual Information vs tx');

    %second case
    im2_neg=255-im1;
    rhos=zeros(size(tx_range));
    qmis=zeros(size(tx_range));
    mis=zeros(size(tx_range));

    for k = 1:length(tx_range)
        tx = tx_range(k);
        new_im2 =nan(size(im2_neg));
        if tx >= 0
            new_im2(:,1:end-tx)=im2_neg(:,tx+1:end);
        else
            new_im2(:,1-tx:end)=im2_neg(:,1:end+tx);
        end
        valids=~isnan(new_im2);
        im1_comp=im1(valids);
        im2_comp=new_im2(valids);
        rhos(k)=corr(im1_comp(:),im2_comp(:));
        joint_hist=zeros(no_bins,no_bins);
        for n = 1:length(im1_comp)
            p1=floor(im1_comp(n)/bin_width)+1;
            p2=floor(im2_comp(n)/bin_width)+1;
            if (p1>=1 && p1<=no_bins) && (p2>=1 && p2<=no_bins)
                joint_hist(p1,p2) = joint_hist(p1,p2)+1;
            end
        end
        joint_pmf=joint_hist/sum(joint_hist(:));
        p_im1=sum(joint_pmf,2);
        p_im2=sum(joint_pmf,1);
        qmis(k)=sum(sum((joint_pmf- p_im1*p_im2).^2));
        mi =0;
        for i = 1:no_bins
            for j = 1:no_bins
                if joint_pmf(i,j)>0 && p_im1(i)>0 && p_im2(j)>0
                    mi=mi+ joint_pmf(i,j)*log(joint_pmf(i,j)/(p_im1(i)*p_im2(j)));
                end
            end
        end
        mis(k) =mi;
    end
    figure;
    imagesc(no_bins, no_bins, joint_hist);  
    axis xy;  
    xlabel('I1 intensity bins');  
    ylabel('I2 intensity bins');  
    title('Joint Histogram - case 2');
    colorbar;

    figure;
    subplot(3,1,1);
    plot(tx_range,rhos,'-o');
    xlabel('tx');
    ylabel('\rho');
    title('Correlation vs tx');

    subplot(3,1,2);
    plot(tx_range,qmis,'-o');
    xlabel('tx');
    ylabel('QMI');
    title('Quadratic Mutual Information vs tx');

    subplot(3,1,3);
    plot(tx_range,mis,'-o');
    xlabel('tx');
    ylabel('MI');
    title('Mutual Information vs tx');

    %third case
    im2_quad=255*(im1.^2)/max(im1(:).^2);
    rhos=zeros(size(tx_range));
    qmis=zeros(size(tx_range));
    mis=zeros(size(tx_range));

    for k = 1:length(tx_range)
        tx = tx_range(k);
        new_im2=nan(size(im2_quad));
        if tx >= 0
            new_im2(:, 1:end-tx)=im2_quad(:,tx+1:end);
        else
            new_im2(:,1-tx:end)=im2_quad(:,1:end+tx);
        end
        valids =~isnan(new_im2);
        im1_comp =im1(valids);
        im2_comp =new_im2(valids);
        rhos(k) = corr(im1_comp(:),im2_comp(:));
        joint_hist =zeros(no_bins,no_bins);
        for n = 1:length(im1_comp)
            p1 = floor(im1_comp(n)/bin_width)+ 1;
            p2 = floor(im2_comp(n)/bin_width)+ 1;
            if (p1>=1 && p1<=no_bins) && (p2>=1 && p2<=no_bins)
                joint_hist(p1,p2) = joint_hist(p1,p2)+1;
            end
        end
        joint_pmf = joint_hist/sum(joint_hist(:));
        p_im1 = sum(joint_pmf, 2);
        p_im2 = sum(joint_pmf, 1);
        qmis(k) = sum(sum((joint_pmf - p_im1*p_im2).^2));
        mi = 0;
        for i = 1:no_bins
            for j = 1:no_bins
                if joint_pmf(i,j)>0 && p_im1(i)>0 && p_im2(j)>0
                    mi =mi + joint_pmf(i,j)*log(joint_pmf(i,j)/(p_im1(i)*p_im2(j)));
                end
            end
        end
        mis(k) =mi;
    end

    figure;
    imagesc(no_bins, no_bins, joint_hist);  
    axis xy;  
    xlabel('I1 intensity bins');  
    ylabel('I2 intensity bins');  
    title('Joint Histogram - case 3');
    colorbar;

    figure;
    subplot(3,1,1);
    plot(tx_range, rhos, '-o');
    xlabel('tx');
    ylabel('\rho');
    title('Correlation vs tx');

    subplot(3,1,2);
    plot(tx_range, qmis, '-o');
    xlabel('tx');
    ylabel('QMI');
    title('Quadratic Mutual Information vs tx');

    subplot(3,1,3);
    plot(tx_range, mis, '-o');
    xlabel('tx');
    ylabel('MI');
    title('Mutual Information vs tx');
end
