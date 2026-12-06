//生成FVP的价格数据---始祖

#include "D:\paper\stationarity\simulation\head\nr3.h"
#include "D:\paper\stationarity\simulation\head\ran.h"
#include "D:\paper\stationarity\simulation\head\gamma.h"
#include "D:\paper\stationarity\simulation\head\deviates.h"
#include "D:\paper\stationarity\simulation\head\Statistics.h"
#include<fstream>
#include <math.h>

#define ntrial 1
#define Day_use 10
#define NOSTEPS 300 //选取步长与生成步长的比
#define Store_num 48   //一天只要48个数据
#define PI acos(-1)

void main()
{
	//compute needed variables
	Int N = NOSTEPS * Store_num; //一天有300*48=14400秒
	Doub DELTA = 1. / N; //每一秒在[0.1]范围内的长度
	Int m = N + 1; //每天的数组长度14401
	Int NAO_comp = N * Day_use + 1; //生成天数的总长度14400*500+1
	Int Store_comp = Store_num * Day_use + 1; //生成天数中选取的数据总长度48*500+1

	/**************************************/
	/*********** para setting *************/
	/**************************************/

	//Pice parameter
	Doub mu_Pc = 0.1;
	Doub rho = 0.2;   //correlation

	//Price jump
	Doub _jintens = 1;//jump intensity
	Doub _jsize = pow(0.004 / 252, 0.5); //jump size sd

	//CIR volatility
	Doub a_CIR = 0.5;
	Doub b_CIR = 1.;
	Doub c_CIR = 1.;

	//Smooth volatility
	Doub alpha_sm = 0.05;
	Doub k_sm = 1.;
	Doub delta_sm = 1./ N;



	/**************************************/
	/****** determine stopping rules ******/
	/**************************************/
	Doub bn = 0.2;
	Int m_burnin = floor(bn * (m - 1)) + 1;

	//定义随机数
	Int random_seed = 10495; //start with 10495, descending with 1 each time
	Normaldev_BM ND(0.0, 1.0, random_seed); //生成（0，1）的标准正态随机数
	Expondev Exp(1., random_seed); //生成指数分布随机数
	Ran ran(random_seed);

	time_t start, end;

	//存储数据所需
	Char iter_char[256] = "";
	Char filesuffix[256] = ".txt";
	Int tmp = 0;



	/************************************/
	/******* auxillary variables ********/
	/************************************/
	//CIR
	VecDoub v_burnin(m_burnin - 1);

	//定义布朗运动向量
	VecDoub bm_vol(m);
	VecDoub bm_corr(m);
	VecDoub bm_price(m);

	//定义波动率向量
	VecDoub ins_vol(m);
	VecDoub ins_vol_2(m);
	VecDoub ins_volcom(m); //添加日历效应的复合波动率---CIR
	VecDoub ins_volcom2(m); //添加日历效应的复合波动率---smooth
	Doub tmp_S = 0.;
	Doub time_ab = 0.;

	//定义一天的价格向量
	VecDoub LP(m);

	Doub v0_burnin = b_CIR * 0.99;
	Doub v_CIR_0 = 0.;
	Doub v_sm_0 = 1.;
	Doub X0 = 3.6;

	Doub last_p = 0.;
	Doub last_v = 0.;
	Doub last_v2 = 0.;
	Doub last_v_cir = 0.;
	Doub last_v_sm = 0.;

	//定义价格输出
	Doub _cusumJS = 0.;

	//计算f function
	VecDoub f_vol(m);
	for (Int i = 0; i < m; i++)
	{
		//f_vol[i] = 3 * pow((i * DELTA - 0.5), 2) + 0.75;
		f_vol[i] = 1;
	}

	//正式循环计算
	start = clock();
	for (Int iter = 0; iter < ntrial; iter++)
	{
		//输出提示
		cout << "The " << iter + 1 << "th sample path is being generated..." << endl;

		//定义xi变量
		Doub xi_sm_1 = ND.dev();
		Doub xi_sm_2 = pow(1. / N, 0.5) * ND.dev();

		cout << "xi_sm_1 is :" << scientific << xi_sm_1 << endl;
		cout << "xi_sm_2 is :" << scientific << xi_sm_2 << endl;

		//定义输出
		tmp = iter + 1;
		_itoa_s(tmp, iter_char, 10);

		/*定义观测价格输出*/
		Char New_XJP[256] = "LogPrice_Iter"; //原假设的价格名称
		strcat_s(New_XJP, iter_char);
		strcat_s(New_XJP, filesuffix);
		MatDoub Xcombine(NAO_comp, 1, 0.);
		MatDoub Store_X(Store_comp, 1, 0.);

		/*定义第一波动率输出*/
		Char New_sigma_1[256] = "Sigma_CIR_Iter";
		strcat_s(New_sigma_1, iter_char);
		strcat_s(New_sigma_1, filesuffix);
		MatDoub Sigma_combine_1(NAO_comp, 1, 0.);
		MatDoub Store_sigma_1(Store_comp, 1, 0.);

		/*定义第二波动率输出*/
		Char New_sigma_2[256] = "Sigma_SM_Iter";
		strcat_s(New_sigma_2, iter_char);
		strcat_s(New_sigma_2, filesuffix);
		MatDoub Sigma_combine_2(NAO_comp, 1, 0.);
		MatDoub Store_sigma_2(Store_comp, 1, 0.);

		//预热CIR波动率初值
		v_burnin[0] = abs(log(exp(v0_burnin) * exp(a_CIR * (b_CIR - v0_burnin) * (1. / N) + c_CIR * pow(v0_burnin, 0.5) * pow(1. / N, 0.5) * ND.dev())));
		for (Int i = 1; i < m_burnin - 1; i++)
		{
			v_burnin[i] = abs(log(exp(v_burnin[i - 1]) * exp(a_CIR * (b_CIR - v_burnin[i - 1]) * (1. / N) + c_CIR * pow(v_burnin[i - 1], 0.5) * pow(1. / N, 0.5) * ND.dev())));
		}
		v_CIR_0 = v_burnin[m_burnin - 2];
		cout << "vo of the CIR process is :" << scientific << v_CIR_0 << endl;

		//按每天循环
		for (Int day_id = 0; day_id < Day_use; day_id++)
		{

			/*******************************/
			/*****价格 X 的随机积分部分*****/
			/*******************************/

			//赋布朗运动初值
			bm_corr[0] = 0;
			bm_vol[0] = 0;

			for (Int i = 1; i < m; i++)
			{
				bm_corr[i] = bm_corr[i - 1] + pow(1. / N, 0.5) * ND.dev();
			}

			//模拟边际之一W_wan
			for (Int i = 1; i < m; i++)
			{
				bm_vol[i] = bm_vol[i - 1] + pow(1. / N, 0.5) * ND.dev();
			}

			//模拟边际之二W
			for (Int i = 0; i < m; i++)
			{
				bm_price[i] = rho * bm_vol[i] + pow((1. - rho * rho), 0.5) * bm_corr[i];
			}

			//根据循环情况为每日价格、波动率向量赋上当日初值
			if (day_id == 0) {
				ins_vol[0] = v_CIR_0;
				ins_vol_2[0] = v_sm_0;
				ins_volcom[0] = v_CIR_0 * f_vol[0];
				ins_volcom2[0] = v_sm_0 * f_vol[0];
				LP[0] = X0;
			}
			else {
				ins_vol[0] = last_v_cir;
				ins_vol_2[0] = last_v_sm;
				ins_volcom[0] = last_v;
				ins_volcom2[0] = last_v2;
				LP[0] = last_p;
			}

			for (Int i = 1; i < m; i++)
			{
				//sigma_1_wan：ins_vol
				ins_vol[i] = abs(log(exp(ins_vol[i - 1]) * exp(a_CIR * (b_CIR - ins_vol[i - 1]) * (1. / N) + c_CIR * pow(ins_vol[i - 1], 0.5) * (bm_vol[i] - bm_vol[i - 1]))));

				//sigma_2_wan：ins_vol_2
				time_ab = day_id + i * DELTA;
				tmp_S = xi_sm_1 * sin(k_sm * PI * time_ab) / sqrt(2) + xi_sm_2 * cos(k_sm * PI * time_ab) / sqrt(2) + b_CIR;
				ins_vol_2[i] = pow((pow(DELTA, 6) * (bm_price[i] - bm_price[i - 1]) / 110 + b_CIR), 2) * pow(tmp_S, 2 * alpha_sm);

				//复合sigma：ins_volsum
				ins_volcom[i] = ins_vol[i] * f_vol[i];
				ins_volcom2[i] = ins_vol_2[i] * f_vol[i];

				//计算原假设下的价格X：LP
				LP[i] = log(exp(LP[i - 1]) * exp(mu_Pc * LP[i - 1] * DELTA + pow(ins_volcom[i - 1], 0.5) * LP[i - 1] * (bm_price[i] - bm_price[i - 1])));
				//LP[i] = log(exp(LP[i - 1]) * exp(mu_Pc * LP[i - 1] * DELTA + pow(ins_volcom2[i - 1], 0.5) * LP[i - 1] * (bm_price[i] - bm_price[i - 1])));
			}

			//为下一次循环铺路
			last_p = LP[m - 1];
			last_v = ins_volcom[m - 1];
			last_v2 = ins_volcom2[m - 1];
			last_v_cir = ins_vol[m - 1];
			last_v_sm = ins_vol_2[m - 1];

			//将当日价格数据存储到总数据中
			if (day_id == 0) {
				Xcombine[0][0] = LP[0];
				Sigma_combine_1[0][0] = ins_volcom[0];
				Sigma_combine_2[0][0] = ins_volcom2[0];
			}
			for (Int i = 1; i < m; i++)
			{
				Xcombine[day_id * N + i][0] = LP[i];
				Sigma_combine_1[day_id * N + i][0] = ins_volcom[i];
				Sigma_combine_2[day_id * N + i][0] = ins_volcom2[i];
			}
		}



		///*******************************/
		///*****为价格 X 引入复合泊松*****/
		///*******************************/

		////定义变量
		//Int _preind = 0;
		//Int _curind = 0;
		//Int countJ = 0;
		//Doub _tau = 0.;
		//Doub JP_preind = _cusumJS;

		//_tau = log(exp(_tau) * exp(Exp.dev() / _jintens));

		//while (_tau <= Day_use) {

		//	countJ = countJ + 1;

		//	_curind = (int)ceil(_tau * N);
		//	_cusumJS = _cusumJS + _jsize * ND.dev();

		//	if (_curind != _preind) {
		//		for (Int j = _preind; j < _curind; j++)
		//		{
		//			Xcombine[j][0] = Xcombine[j][0] + JP_preind;
		//		}

		//		JP_preind = _cusumJS;
		//		_preind = _curind;
		//	}
		//	else {
		//		JP_preind = _cusumJS;
		//	}

		//	_tau = log(exp(_tau) * exp(Exp.dev() / _jintens));
		//}

		//for (Int j = _preind; j < NAO_comp; j++)
		//{
		//	Xcombine[j][0] = Xcombine[j][0] + JP_preind;
		//}



		/**************************/
		/*****存储实际所需数据*****/
		/**************************/

		//只存储观测时刻的数据
		Int id = 0;//用于生成时刻上取数的游标

		for (Int X_id = 0; X_id < Store_comp; X_id++)
		{
			//计算生成时刻并取当时的数据
			id = X_id * NOSTEPS;
			Store_X[X_id][0] = Xcombine[id][0];

			//检验输出：两种波动率
			Store_sigma_1[X_id][0] = Sigma_combine_1[id][0];
			Store_sigma_2[X_id][0] = Sigma_combine_2[id][0];
		}

		end = clock();
		cout << "The total computing time in second is: " << double(end - start) / CLOCKS_PER_SEC << endl;

		////存储文件
		//AtoT(Store_X, Store_comp, 1, New_XJP);

		//检验输出：两种波动率
		AtoT(Store_sigma_1, Store_comp, 1, New_sigma_1);
		AtoT(Store_sigma_2, Store_comp, 1, New_sigma_2);

	}

	cout << "We're done!" << endl;

}