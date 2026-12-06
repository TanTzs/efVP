#define PI 3.141592653589793
#define MAX_LINES 46800000       //different # would possibly cause dynamic memory allocation problems when calling Tran function
#define MAX_IN_LINE 2

#define FALSE 0
#define TRUE 1


Doub Max(double x,double y);
Int Round(double x);
void Tran(double myarray[MAX_LINES][MAX_IN_LINE],const char *FileName,int *Rown,int *Coln);
//void Tran(double** myarray,const char *FileName,int *Rown,int *Coln);
void AtoT(MatDoub &A,Int Row_Number,int Col_Number,const char *fn);
void COVMAT(MatDoub_I &Para,MatDoub &CovMat);

Doub Max(double x,double y)
{
	if(x>=y) return x; else return y;
}

Int Round(double x)
{
	if((x-floor(x))>=0.5) return (int) floor(x)+1; else return (int) floor(x);
}

void Tran(double myarray[MAX_LINES][MAX_IN_LINE],const char *FileName,int *Rown,int *Coln)
{
  int secondarg=0,end=0,firstarg=0;
  string line,tempnum;

  int totalargs[MAX_LINES];
  
  ifstream myfile (FileName);
  
  memset(myarray,0,MAX_LINES*MAX_IN_LINE);
  memset(totalargs,0,MAX_LINES);

  if (myfile.is_open()) 
  {

    while(!myfile.eof()) {
      getline(myfile,line);

      while((end=line.find('	',0))!=string::npos) 
	  {
        tempnum=line.substr(0,end);
        myarray[firstarg][secondarg]=atof(tempnum.c_str());
        secondarg++;
        line.erase(0,end+1);
      }
      tempnum=line.substr(0,line.length());
      myarray[firstarg][secondarg]=atof(tempnum.c_str());
      totalargs[firstarg]=secondarg;
      firstarg++;
      secondarg=0;
    }
  } 
  else 
  {
    cout << "cannot open";
  }
  *Rown=firstarg;*Coln=totalargs[0]+1;
}


/*void Tran(double** myarray,const char *FileName,int *Rown,int *Coln)
{
  int secondarg = 0,end = 0,firstarg = 0;
  string line,tempnum;

  int *totalargs = new int [MAX_LINES];
  myarray = new Doub *[MAX_LINES];
  for(Int i = 0; i < MAX_LINES; i++)
  {
	  myarray[i] = new Doub [2];
  }

  ifstream myfile (FileName);
  
  memset(myarray,0,MAX_LINES*MAX_IN_LINE);
  memset(totalargs,0,MAX_LINES);

  if (myfile.is_open()) 
  {

    while(!myfile.eof()) {
      getline(myfile,line);

      while((end=line.find('	',0))!=string::npos) 
	  {
        tempnum=line.substr(0,end);
        myarray[firstarg][secondarg]=atof(tempnum.c_str());
        secondarg++;
        line.erase(0,end+1);
      }
      tempnum=line.substr(0,line.length());
      myarray[firstarg][secondarg]=atof(tempnum.c_str());
      totalargs[firstarg]=secondarg;
      firstarg++;
      secondarg=0;
    }
  } 
  else 
  {
    cout << "cannot open";
  }
  *Rown = firstarg;
  *Coln = totalargs[0] + 1;
  delete[] totalargs;
}*/

void AtoT(MatDoub &A,Int Row_Number,int Col_Number,const char *fn)
{
  int j=0;
  ofstream myfile;
  myfile.precision(8);
  myfile.setf(ios::fixed,ios::floatfield);
  myfile.open(fn);
  for(int i=0;i<Row_Number;i++)
  {
    for(j=0;j<Col_Number-1;j++)
    {
      myfile<<scientific<<A[i][j]<<"\t";
    }
    myfile<<scientific<<A[i][j];
    myfile<<"\n";
  }
  myfile.close();
}

void COVMAT(MatDoub_I &Para,MatDoub &CovMat)
{
	Int rown = Para.nrows(), coln = Para.ncols();
	MatDoub Cov(coln,coln);
	for(Int i = 0; i < coln; i++)
	{
		for(Int j = 0; j < coln; j++)
		{
			Cov[i][j] = 0;
		}
	}
	VecDoub avg(coln);
	for(Int i = 0; i < coln; i++) avg[i] = 0;
    for(Int i = 0; i < coln; i++)
	{
		for(Int j = 0; j < rown; j++)
		{
			avg[i]+=Para[j][i];
		}
		avg[i] = avg[i]/rown;
	}
	for(Int i = 0; i < coln; i++)
	{
		for(Int j = i; j < coln; j++)
		{
			for(Int l = 0; l < rown; l++)
			{
				Cov[i][j]+=(Para[l][i]-avg[i])*(Para[l][j]-avg[j]);
			}
			Cov[i][j] = Cov[i][j]/rown;
		}
	}
	for(Int i = 1; i < coln; i++)
	{
		for(Int j = 0; j < i; j++)
		{
			Cov[i][j] = Cov[j][i];
		}
	}
	CovMat=Cov;
}
