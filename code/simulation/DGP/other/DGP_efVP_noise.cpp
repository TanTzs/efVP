#include "C:\Users\ZHAO\Desktop\DGP-efVP\nr3.h"
#include "C:\Users\ZHAO\Desktop\DGP-efVP\ran.h"
#include "C:\Users\ZHAO\Desktop\DGP-efVP\gamma.h"
#include "C:\Users\ZHAO\Desktop\DGP-efVP\deviates.h"
#include "C:\Users\ZHAO\Desktop\DGP-efVP\Statistics.h"
#include<fstream>
#include <math.h>

#define ntrial 500 // 【500个轨道】
#define Day_use 1250 // 100,500和1500三组
#define NOSTEPS 30 //选取步长与生成步长的比，对应的是：288--300，1440--60，2880--30，现在是24小时
#define Store_num 2880   //一天2880个数据，即n的取值
#define PI acos(-1)

void main()
{
	//定义随机数
	Int random_seed = 20001; //start with 10000
	Normaldev_BM ND(0.0, 1.0, random_seed); //生成（0，1）的标准正态随机数
	Expondev Exp(1., random_seed); //生成指数分布随机数 (应该是为了Jump生成的)
	Ran ran(random_seed);

	//compute needed variables
	Int N = NOSTEPS * Store_num;  //一天内总共生成的数据个数
	Doub DELTA = 1. / N; //每一秒在[0.1]范围内的长度
	Int m = N + 1; //每天的数组长度，【每秒一个数据，加上前一天最后一秒的数据】
	Int NAO_comp = N * Day_use + 1; //生成天数的总长度，【每天有N个数据，然后总共有Day_use天,然后有NDay_use+1的数据，第0秒的价格】
	Int Store_comp = Store_num * Day_use + 1; //生成天数中选取的数据总长度【我们需要的观测数据】
	time_t start, end;

	/**************************************/
	/*********** para setting *************/
	/**************************************/

	//Stock 1
	Doub mu_1 = 0.0005; Doub rho_1 = -0.5; 
	Doub lambda_1 = 0.6; Doub eta_1 = 0.4068; Doub xi_1 = 0.6; //上一个版本是lambda_1 = 4,xi_1 = 1.8; 我们尝试设其更改为lambda_1 =  0.6, xi_1 = 0.6. 尝试看看efVP的结果.
	Doub lambda_1_tilde = 0.693; Doub nu_1_OU = 1.; Doub alpha_1_OU = 0.1; 
	Doub _jintens_1 = 0.19; Doub _jsize_1 = 0.006; //jump size sd

	//Theoretical mean value of compound sigma_breve
	Doub sigma_1_mean = eta_1 + nu_1_OU * alpha_1_OU;

	//存储数据所需
	Char iter_char[256] = ""; Char filesuffix[256] = ".txt"; Int tmp = 0;

	/************************************/
	/******* auxillary variables ********/
	/************************************/

	//定义价格里的布朗运动向量
	VecDoub bm_price_1(m); VecDoub bm_price_tmp(m);

	//定义波动率里的布朗运动向量
	VecDoub bm_CIR_1(m); 
	VecDoub bm_CIR_tmp_1(m); 

	//定义波动率向量
	VecDoub ins_vol_1(m); VecDoub ins_volbns_1(m);
	VecDoub ins_vol_1_sum(m); 
	VecDoub ins_vol_1_time(m);
	VecDoub ins_vol_1_CIR_time(m); VecDoub ins_volbns_1_time(m);

	//定义一天的价格向量
	VecDoub LP_1(m); 

	/***************************/
	/********** vol 1 **********/
	/***************************/

	//vol1 mean
	std::ifstream new_inFile_1;
	VecDoub g1_vol(m, 0.);//【装入了数据】

	Doub element_1; Int row_1 = 0;

	//读取数据
	new_inFile_1.open("C:\\Users\\ZHAO\\Desktop\\DGP-efVP\\2019_to_2023_g_I_square.txt");
	if (new_inFile_1.is_open()) {
		while (new_inFile_1 >> element_1)
		{
			g1_vol[row_1++] = element_1;
		}
	}
	new_inFile_1.close();
	// Separate random-number generator for observation noise
	Normaldev_BM ND_noise(0.0, 1.0, random_seed + 1000003);

	// Average target intraday variance
	Doub g_bar = 0.0;
	for (Int i = 0; i < N; ++i) {
		g_bar += g1_vol[i];
	}
	g_bar /= N;

	// Noise SD relative to a typical sampled diffusion return
	Doub noise_ratio = 0.2;
	Doub noise_sd = noise_ratio * sqrt(g_bar / Store_num);
	/******************************/
	/********** 剩余参数 **********/
	/******************************/
	
	// 这参数用来干嘛的?? 好像是用来给non-gaussian相关的东西
	//BNS OU: vol 1
	Doub v_eta_1 = 0.; Doub infrep_c_1 = 0.; Doub bns_spvpre_1 = 0.; Doub bns_spv_1 = 0.;

	//波动率预热
	Doub bn = 0.2; //0.2是个非常拍脑袋的数值了
	Int m_burnin = floor(bn * (m - 1)) + 1; //预热部分的长度//m是每天的所有数据的长度+1，在这里也就是说选了14400的0.2+1那么多来进行预热
	VecDoub v1_burnin(m_burnin - 1); 
	Doub v1_bur = eta_1 * 0.99;

	//正式循环计算
	start = clock();
	for (Int iter = 0; iter < ntrial; iter++)
	{

		//初始参数
		Doub X1_0 = 3.6; 
		Doub v1_0 = 0.5; 
		Doub bns_vol1_0 = 0.; 
		Doub _cusumJS_1 = 0.; 

		//定义last参数
		Doub last_p1 = 0.; 
		Doub last_v1 = 0.; Doub last_v1_sum = 0.;
		Doub last_v1_time = 0.;

		//输出提示
		cout << "DGP1_efVP_lambda_0dot6_ " << iter + 1 << "th sample path is being generated..." << endl;

		//定义输出
		tmp = iter + 1;
		_itoa_s(tmp, iter_char, 10);

		/*定义价格1输出*/
		Char New_XJP_1[256] = "LogPrice_I_Iter";
		strcat_s(New_XJP_1, iter_char);
		strcat_s(New_XJP_1, filesuffix);
		MatDoub Xcombine_1(NAO_comp, 1, 0.);
		MatDoub Xcombine_1_nojump(NAO_comp, 1, 0.); // 和 Xcombine_1 尺寸一致
		MatDoub Store_X1(Store_comp, 1, 0.);
		MatDoub Store_X1_nojump(Store_comp, 1, 0.);

		/*定义第一波动率输出*/
		Char New_sigma_1[256] = "Sigma_SM_I_Iter";
		strcat_s(New_sigma_1, iter_char);
		strcat_s(New_sigma_1, filesuffix);
		MatDoub Sigma_combine_1(NAO_comp, 1, 0.);//Nao_comp行，1列 ，初始化全是0元素【这个就是所有的数据，但是我们用不了NAo_comp这么多，只需Store_comp这么多】
		MatDoub Store_sigma_1(Store_comp, 1, 0.);

		/*定义未加时间趋势的第一波动率输出*/
		Char New_sigma_1_tilde[256] = "Sigma_tilde_SM_I_Iter";
		strcat_s(New_sigma_1_tilde, iter_char);
		strcat_s(New_sigma_1_tilde, filesuffix);
		MatDoub Sigma_combine_1_tilde(NAO_comp, 1, 0.);
		MatDoub Store_sigma_1_tilde(Store_comp, 1, 0.);

		MatDoub Sigma_combine_1_CIR(NAO_comp, 1, 0.);
		MatDoub Store_Sigma_combine_1_CIR(Store_comp, 1, 0.);

		MatDoub Sigma_combine_1_NonGaussianOU(NAO_comp, 1, 0.);
		MatDoub Store_Sigma_combine_1_NonGaussianOU(Store_comp, 1, 0.);

		//第一支波动率预热
		v1_burnin[0] = abs(log(exp(v1_bur) * exp(lambda_1 * (eta_1 - v1_bur) * DELTA + xi_1 * pow(v1_bur, 0.5) * pow(DELTA, 0.5) * ND.dev())));
		for (Int i = 1; i < m_burnin - 1; i++)
		{
			v1_burnin[i] = abs(log(exp(v1_burnin[i - 1]) * exp(lambda_1 * (eta_1 - v1_burnin[i - 1]) * DELTA + xi_1 * pow(v1_burnin[i - 1], 0.5) * pow(DELTA, 0.5) * ND.dev())));
		}
		v1_0 = v1_burnin[m_burnin - 2];//已经填满了v1_burning这个向量，其代表了波动率1在预热阶段各秒的取值
		cout << "v1_0 is :" << scientific << v1_0 << endl;

		bns_vol1_0 = Exp.dev() * alpha_1_OU;
		bns_spvpre_1 = bns_vol1_0;

		//按每天循环
		for (Int day_id = 0; day_id < Day_use; day_id++)
		{

			/**********************/
			/*一、计算随机的rho(t)*/
			/**********************/

			/********************/
			/*二、赋布朗运动初值*/
			/********************/

			//计算两个价格中的布朗运动
			//1---赋予初值
			bm_price_1[0] = 0;
			bm_price_tmp[0] = 0;

			//2---计算复合值
			for (Int i = 1; i < m; i++)
			{
				bm_price_1[i] = bm_price_1[i - 1] + pow(DELTA, 0.5) * ND.dev();
				bm_price_tmp[i] = bm_price_tmp[i - 1] + pow(DELTA, 0.5) * ND.dev();//是一个无关的价格序列
			}

			//计算stock 1 CIR的布朗运动
			//1---赋予初值
			bm_CIR_1[0] = 0;
			bm_CIR_tmp_1[0] = 0; //用来整出个和Price相关的驱动波动率的布朗运动(即CIR_1)

			//2---计算复合值
			for (Int i = 1; i < m; i++)
			{
				bm_CIR_tmp_1[i] = bm_CIR_tmp_1[i - 1] + pow(DELTA, 0.5) * ND.dev();
			}

			for (Int i = 0; i < m; i++)
			{
				bm_CIR_1[i] = rho_1 * bm_price_1[i] + pow((1. - rho_1 * rho_1), 0.5) * bm_CIR_tmp_1[i];
			}

			//至此, 波动率的CIR布朗运动有了, 价格的布朗运动有了

			/****************/
			/*三、正式计算*/
			/****************/

			//根据循环情况为每日价格、波动率向量赋上当日初值
			if (day_id == 0) {
				ins_vol_1[0] = v1_0; 
				ins_volbns_1[0] = bns_vol1_0; 
				ins_vol_1_sum[0] = v1_0 + bns_vol1_0; 
				ins_vol_1_CIR_time[0] = v1_0 * (g1_vol[0]) / sigma_1_mean;
				ins_volbns_1_time[0] = bns_vol1_0 * (g1_vol[0]) / sigma_1_mean;
				ins_vol_1_time[0] = (v1_0 + bns_vol1_0) * (g1_vol[0]) / sigma_1_mean;
				LP_1[0] = X1_0; 
			}
			else {
				ins_vol_1[0] = last_v1; 
				ins_vol_1_sum[0] = last_v1_sum; 
				ins_vol_1_time[0] = last_v1_sum * (g1_vol[0]) / sigma_1_mean;

				ins_vol_1_CIR_time[0] = last_v1 * (g1_vol[0]) / sigma_1_mean;
				ins_volbns_1_time[0] = (last_v1_sum - last_v1) * (g1_vol[0]) / sigma_1_mean;
				LP_1[0] = last_p1;
			}

			for (Int i = 1; i < m; i++)
			{
				//计算第一波动率的第一成分
				ins_vol_1[i] = abs(log(
					exp(ins_vol_1[i - 1])
					* exp(lambda_1 * (eta_1 - ins_vol_1[i - 1]) * (DELTA))
					* exp(xi_1 * pow(ins_vol_1[i - 1], 0.5) * (bm_CIR_1[i] - bm_CIR_1[i - 1]))
				));

				//计算第一波动率的第二成分
				v_eta_1 = 0.;

				infrep_c_1 = Exp.dev() / (DELTA * lambda_1_tilde * nu_1_OU);
				while (infrep_c_1 <= 1) {
					v_eta_1 = v_eta_1 + log(1 / infrep_c_1) * exp(DELTA * lambda_1_tilde * ran.doub());
					infrep_c_1 = infrep_c_1 + Exp.dev() / (DELTA * lambda_1_tilde * nu_1_OU);
				}
				v_eta_1 = alpha_1_OU * exp(-DELTA * lambda_1_tilde) * v_eta_1;
				bns_spv_1 = exp(-DELTA * lambda_1_tilde) * bns_spvpre_1 + v_eta_1;

				bns_spvpre_1 = bns_spv_1;
				ins_volbns_1[i] = bns_spv_1;

				//求和汇总
				ins_vol_1_sum[i] = ins_vol_1[i] + ins_volbns_1[i];

				ins_vol_1_CIR_time[i] = ins_vol_1[i] * (g1_vol[i]) / sigma_1_mean;
				ins_volbns_1_time[i] = ins_volbns_1[i] * (g1_vol[i]) / sigma_1_mean;
				//添加时间趋势
				ins_vol_1_time[i] = ins_vol_1_sum[i] * (g1_vol[i]) / sigma_1_mean;

				//计算第一价格
				LP_1[i] = log(exp(LP_1[i - 1] + mu_1 * DELTA) * exp(pow(ins_vol_1_time[i - 1], 0.5) * (bm_price_1[i] - bm_price_1[i - 1])));

				//计算第二价格

			}

			//为下一次循环铺路
			last_v1 = ins_vol_1[m - 1];
			last_v1_sum = ins_vol_1_sum[m - 1];
			last_p1 = LP_1[m - 1];

			//将当日数据存储到总数据中
			if (day_id == 0) {
				Sigma_combine_1_tilde[0][0] = ins_vol_1_sum[0];
				
				Sigma_combine_1[0][0] = ins_vol_1_time[0];
				
				Sigma_combine_1_CIR[0][0] = ins_vol_1_CIR_time[0];
				Sigma_combine_1_NonGaussianOU[0][0] = ins_volbns_1_time[0];
				Xcombine_1[0][0] = LP_1[0];
				
			}
			for (Int i = 1; i < m; i++)
			{
				Sigma_combine_1_tilde[day_id * N + i][0] = ins_vol_1_sum[i];
				
				Sigma_combine_1[day_id * N + i][0] = ins_vol_1_time[i];
				
				Sigma_combine_1_CIR[day_id * N + i][0] = ins_vol_1_CIR_time[i];
				Sigma_combine_1_NonGaussianOU[day_id * N + i][0] = ins_volbns_1_time[i];
				
				Xcombine_1[day_id * N + i][0] = LP_1[i];
			}

		}

		for (int i = 0; i < NAO_comp; ++i) {
			Xcombine_1_nojump[i][0] = Xcombine_1[i][0]; // 存储nojump的价格
		}
		
		/***************************************/
		/*****为价格 1 引入复合泊松过程部分*****/
		/***************************************/

		//定义变量
		Doub _tau_1 = 0.;

		Int _preind_1 = 0, _curind_1 = 0;
		Doub JP_preind_1 = _cusumJS_1; //第一个跳跃的大小是0

		Doub _newexp = 0.;
		_newexp = Exp.dev() / _jintens_1;
		_tau_1 = _tau_1 + _newexp;
		//_tau_1 = log(exp(_tau_1) * exp(Exp.dev() / _jintens_1));//use annualized parameter setting
		// _tau_1增加了一个指数变量的时间间隔；单位是天；
		Int countJ_1 = 0;

		while (_tau_1 <= Day_use) {//check if it is correct
			//_tau是泊松过程的累计时间，而break_iter相当于天数
			//cout << "old time interval: " << _tau_1 << endl;
			//cout << "Day_use: " << Day_use << endl;
			countJ_1 = countJ_1 + 1; // 用来判断跳了几次

			_curind_1 = (int)ceil(_tau_1 * (m - 1));//to be double checked // 是出现跳跃的日内时间点
			_cusumJS_1 = _cusumJS_1 + _jsize_1 * ND.dev(); //跳跃的大小累加了？是的，因为后续的没有加之前的跳跃

			if (_curind_1 != _preind_1)
			{

				for (Int j = _preind_1; j < _curind_1; j++)
				{
					Xcombine_1[j][0] = Xcombine_1[j][0] + JP_preind_1;//在出现跳跃后，增加跳跃
				}

				//JP[_curind][0] = _cusumJS;
				JP_preind_1 = _cusumJS_1; //遇到了跳跃了，可以增加一个跳跃大小了
				_preind_1 = _curind_1; // 初始位置变为之前发生跳跃的位置了
			}
			else
			{
				JP_preind_1 = _cusumJS_1;//遇到了跳跃了，可以增加一个跳跃大小了
			}
			Doub _newexp = 0.;
			_newexp = Exp.dev() / _jintens_1;
			_tau_1 = _tau_1 + _newexp;
			//_tau_1 = log(exp(_tau_1) * exp(Exp.dev() / _jintens_1));

			//cout << "new exp interval: " << _newexp << endl;
			//cout <<"new time interval: " << _tau_1 << endl;
		}

		for (Int j = _preind_1; j < NAO_comp; j++)
		{
			//JP[j][0] = JP[_preind][0];
			Xcombine_1[j][0] = Xcombine_1[j][0] + JP_preind_1;
		}

		/**************************/
		/*****存储实际所需数据*****/
		/**************************/

		//只存储观测时刻的数据
		Int id = 0;//用于生成时刻上取数的游标

		for (Int X_id = 0; X_id < Store_comp; X_id++)
		{
			id = X_id * NOSTEPS;

			//计算生成时刻并取当时的价格数据
			Store_X1[X_id][0] =
				Xcombine_1[id][0] + noise_sd * ND_noise.dev();
			Store_X1_nojump[X_id][0] = Xcombine_1_nojump[id][0];

			//检验输出：两种波动率和rho
			Store_sigma_1_tilde[X_id][0] = Sigma_combine_1_tilde[id][0];
			
			Store_sigma_1[X_id][0] = Sigma_combine_1[id][0];

			Store_Sigma_combine_1_CIR[X_id][0] = Sigma_combine_1_CIR[id][0];
			Store_Sigma_combine_1_NonGaussianOU[X_id][0] = Sigma_combine_1_NonGaussianOU[id][0];
		}

		end = clock();
		cout << "The total computing time in second is: " << double(end - start) / CLOCKS_PER_SEC << endl;

		////存储文件
		std::string newLogPricePath = "C:\\Users\\ZHAO\\Desktop\\DGP-efVP\\noise\\noise_project\\" +
			std::string(New_XJP_1);
		std::string newnojumpLogPricePath = "E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\DGP_data\\Sim_Data\\efVP_lambda_0dot6_EURUSD\\LogPrice_nojump\\" +
			std::string(New_XJP_1);
		std::string newVolPath = "C:\\Users\\ZHAO\\Desktop\\DGP-efVP\\noise\\noise_project\\" +
			std::string(New_sigma_1);
		std::string newVolTildePath = "E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\DGP_data\\Sim_Data\\efVP_lambda_0dot6_EURUSD\\Vol_tilde\\" +
			std::string(New_sigma_1_tilde);
		std::string newVolCIRPath = "E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\DGP_data\\Sim_Data\\efVP_lambda_0dot6_EURUSD\\Vol_CIR\\" +
			std::string(New_sigma_1_tilde);
		std::string newVolNonGaussianOUPath = "E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\DGP_data\\Sim_Data\\efVP_lambda_0dot6_EURUSD\\Vol_NonGaussianOU\\" +
			std::string(New_sigma_1_tilde);


		//检验输出
		AtoT(Store_X1, Store_comp, 1, newLogPricePath.c_str());
		//AtoT(Store_X1_nojump, Store_comp, 1, newnojumpLogPricePath.c_str());
		//AtoT(Store_sigma_1_tilde, Store_comp, 1, newVolTildePath.c_str());
		
		AtoT(Store_sigma_1, Store_comp, 1, newVolPath.c_str());
		//AtoT(Store_Sigma_combine_1_CIR, Store_comp, 1, newVolCIRPath.c_str());
		//AtoT(Store_Sigma_combine_1_NonGaussianOU, Store_comp, 1, newVolNonGaussianOUPath.c_str());

	}

	cout << "We're done!" << endl;

}