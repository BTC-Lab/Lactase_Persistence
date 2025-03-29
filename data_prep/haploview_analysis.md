plink --allow-no-sex --make-bed --out lactose_european --vcf lactose.PGx_phased.european.vcf.gz
plink --allow-no-sex --recode --out lactose_european --vcf lactose.PGx_phased.european.vcf.gz
plink --file selected_haploview_African --recode HV --snps-only just-acgt --out selected_haploview_African
mv selected_haploview_African.chr-2.info selected_haploview_African.chr-2.original.info
awk '{ if ($1 == ".") $1 = "pos" $2; print }' selected_haploview_African.chr-2.original.info > selected_haploview_African.chr-2.info
