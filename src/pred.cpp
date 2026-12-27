#include "slemm.h"

void computeTotalGeneticValuePLINK(
	const std::string marker_estimate_file,
	const std::string binary_genotype_file_prefix,
	const std::string output_file)
{
	std::ifstream ifs;
	std::string line;
	// marker effects
	ifs.open(marker_estimate_file);
	if(!ifs.is_open()) {
		std::cout<<"Cannot open "<<marker_estimate_file<<std::endl;
		exit(1);
	}
	std::cout<<"Reading SNP ESTIMATE file from ["+marker_estimate_file+"]."<<std::endl;
	std::getline(ifs, line);
	std::map<std::string, double> marker2eff;
	std::map<std::string, std::string> marker2allele;
	while (std::getline(ifs, line)) {
		std::vector<std::string> cols = StrFunc::split(line, ',');
		if(cols.size() < 10 || cols[0].empty() || cols[9].empty()) continue;
		marker2eff[cols[0]] = std::stod(cols[9]);
		marker2allele[cols[0]] = cols[3];
	}
	ifs.close();
	// read individual list file
	std::string indi_file = binary_genotype_file_prefix + ".fam";
	ifs.open(indi_file);
	if(!ifs.is_open()) {
		std::cout<<"Cannot open "<<indi_file<<std::endl;
		exit(1);
	}
	std::cout<<"Reading PLINK FAM file from ["+indi_file+"]."<<std::endl;
	std::vector<std::string> indi;
	std::stringstream ss;
	std::string pid;
	while( std::getline(ifs, line) ){
	// line content: Family_ID Within-family_ID Within-family_ID_of_father Within-family_ID_of_mother Sex Case-control_phenotype
		if(line.size() < 3) continue;
		ss.str(line);
		ss >> pid >> pid;
		indi.push_back(pid);
	}
	ifs.clear();
	ifs.close();

	// read marker list file
	std::string marker_file = binary_genotype_file_prefix + ".bim";
	ifs.open(marker_file);
	if(!ifs.is_open()) {
		std::cout<<"Cannot open "<<marker_file<<std::endl;
		exit(1);
	}
	std::vector<double> alpha;
	std::vector<bool> bmarker;
	std::vector<bool> bflip;
	std::string str_buf;
	std::string snp_buf;
	std::string a1_buf;
	std::cout<<"Reading PLINK BIM file from ["+marker_file+"]."<<std::endl;
	while(ifs) {
		ifs>>str_buf;  // chromosome
		if(ifs.eof()) break;
		ifs>>snp_buf;  // variant name
		ifs>>str_buf;  // genetic dist
		ifs>>str_buf;  // bp position
		ifs>>a1_buf;   // allele 1
		ifs>>str_buf;  // allele 2
		
		if(marker2eff.find(snp_buf) != marker2eff.end()) {
			if(a1_buf != marker2allele[snp_buf]) bflip.push_back(true);
			else bflip.push_back(false);
			alpha.push_back( marker2eff[snp_buf] );
			bmarker.push_back(true);
		} else {
			bflip.push_back(false);
			alpha.push_back(0.0);
			bmarker.push_back(false);
		}
	}
	ifs.clear();
	ifs.close();

	unsigned snp_num = bmarker.size();
	unsigned indi_num = indi.size();
	unsigned i=0;
	// indices of the SNPs to be used
	std::vector<unsigned> snp_idx;
	for(i=0; i<snp_num; ++i) if(bmarker[i]) snp_idx.push_back(i);
	if(snp_idx.empty()) throw("\nNo SNPs found both in estimate file and in genotype file.\n");

	//read binary genotype file
	std::string binary_genotype_file = binary_genotype_file_prefix + ".bed";
	ifs.open(binary_genotype_file, std::ifstream::binary);
	std::cout<<"Reading PLINK BED file from ["+binary_genotype_file+"] in SNP-major format..."<<std::endl;
	// g = Z * alpha
	VectorXd tgv;
	tgv.setZero(indi_num);

	// Read genotype in SNP-major mode
	// 00  Homozygous for first allele in .bim file
	// 11  Homozygous for second allele in .bim file
	// 01  Missing genotype
	// 10  Heterozygous
	// allele counts of the four individuals in a byte: [0] as is and [1] with alleles flipped
	std::vector<double> gtable(2*256*4);
	std::vector<unsigned> mtable(256, 0); // number of missing genotypes in a byte
	for(int g=0; g<256; ++g) for(int t=0; t<4; ++t) {
		int code = (g >> (2*t)) & 3;
		int count = (code & 1) + (code >> 1);
		gtable[g*4+t] = count;
		gtable[(256+g)*4+t] = 2 - count;
		if(code == 1) mtable[g] ++;
	}
	// Read a batch of SNPs at a time, and then process individuals in parallel.
	// SNP effects are summed in the same order for every individual regardless of threads.
	const size_t snp_bytes = (size_t(indi_num) + 3) / 4;
	const size_t batch_size = 500;
	const size_t chunk_bytes = 1024;
	const int chunk_num = (snp_bytes + chunk_bytes - 1) / chunk_bytes;
	std::vector<char> bed_buf(snp_bytes * std::min(batch_size, snp_idx.size()));
	unsigned long long missing_num = 0;
	for(size_t s0=0; s0<snp_idx.size(); s0+=batch_size) {
		const size_t batch_num = std::min(batch_size, snp_idx.size() - s0);
		for(size_t s=0; s<batch_num; ++s) {
			// no seeking between adjacent SNPs, which would discard the file buffer
			if(s0+s == 0 || snp_idx[s0+s] != snp_idx[s0+s-1] + 1) ifs.seekg(3 + std::streamoff(snp_idx[s0+s]) * std::streamoff(snp_bytes));
			ifs.read(&bed_buf[s*snp_bytes], snp_bytes);
			if(!ifs) throw("Error: problem with the BED file ... has the FAM/BIM file been changed?");
		}
		#pragma omp parallel for schedule(static) reduction(+:missing_num)
		for(int c=0; c<chunk_num; ++c) {
			const size_t byte_start = c * chunk_bytes;
			const size_t byte_end = std::min(byte_start + chunk_bytes, snp_bytes);
			const size_t full_end = std::min(byte_end, size_t(indi_num) / 4); // bytes with four individuals
			for(size_t s=0; s<batch_num; ++s) {
				const unsigned char* bed_row = reinterpret_cast<const unsigned char*>(&bed_buf[s*snp_bytes]);
				const double eff = alpha[snp_idx[s0+s]];
				const double* table = &gtable[bflip[snp_idx[s0+s]] ? 256*4 : 0];
				size_t p = byte_start;
				for(; p<full_end; ++p) {
					const double* t = table + size_t(bed_row[p])*4;
					double* out = tgv.data() + p*4;
					for(int q=0; q<4; ++q) out[q] += t[q] * eff;
					missing_num += mtable[bed_row[p]];
				}
				for(; p<byte_end; ++p) {
					for(size_t q=0; p*4+q<indi_num; ++q) {
						tgv[p*4+q] += table[size_t(bed_row[p])*4+q] * eff;
						if(((bed_row[p] >> (2*q)) & 3) == 1) missing_num ++;
					}
				}
			}
		}
	}
	ifs.clear();
	ifs.close();
	if(missing_num > 0) std::cout<<"Warning: "<<missing_num<<" missing genotypes are found and treated as heterozygous."<<std::endl;
	
	std::ofstream ofs;
	ofs.open(output_file);
	ofs<<"IID,GEBV\n";
	for(i=0; i<indi_num; ++i)
		ofs<<indi[i]<<','<<tgv[i]<<"\n";
	ifs.close();
	
}

void cal_dgv(
	const std::string marker_estimate_file,
	const std::string binary_genotype_file,
	const std::string output_file)
{
	if(file_check(binary_genotype_file + ".fam") && file_check(binary_genotype_file + ".bim") && file_check(binary_genotype_file + ".bed"))
		computeTotalGeneticValuePLINK(marker_estimate_file, binary_genotype_file, output_file);
	else throw("\nError: bed/bim/fam fileset NOT found.\n");
}
