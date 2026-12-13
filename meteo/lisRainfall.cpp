/*************************************************************************
**  openLISEM: a spatial surface water balance and soil erosion model
**  Copyright (C) 1992, 2003, 2016, 2024  Victor Jetten
**  contact: v.g.jetten AD utwente DOT nl
**
**  This program is free software: you can redistribute it and/or modify
**  it under the terms of the GNU General Public License GPLv3 as published by
**  the Free Software Foundation, either version 3 of the License, or
**  (at your option) any later version.
**
**  This program is distributed in the hope that it will be useful,
**  but WITHOUT ANY WARRANTY; without even the implied warranty of
**  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
**  GNU General Public License for more details.
**
**  You should have received a copy of the GNU General Public License
**  along with this program. If not, see <http://www.gnu.org/licenses/>.
**
**  Authors: Victor Jetten, Bastian van de Bout, Meindert Commelin
**  Developed in: MingW/Qt/, GDAL, PCRaster
**  website, information and code: https://github.com/vjetten/openlisem
**
*************************************************************************/

//#include <memory>
//#include <QMessageBox>
//#include "io.h"
#include "model.h"
#include "operation.h" // countUnits


//---------------------------------------------------------------------------
// read the input text file with list of maps, check the filenames and add to a record with time in minutes
void TWorld::GetSpatialMeteoData(QString name, int typ)
{
    METEO_LIST rl;
    QString S;
    QStringList rainRecs;
    int nrSeries = 0;
    QString errorS = "Rainfall";
    if (typ == 1) errorS = "Evapotranspiration";
    if (typ == 2) errorS = "Snowmelt";

    QFile fff(name);
    QFileInfo fi(name);
    if (!fi.exists()) {
        ErrorString = errorS + " file not found: " + name;
        throw 1;
    }

    // read all lines in the text file
    if (!fff.open(QIODevice::ReadOnly | QIODevice::Text)) {
        ErrorString = errorS + " file cannot be opened: " + name;
        throw 1;
    };
    while (!fff.atEnd())
    {
        S = fff.readLine();
        if (S.contains("\n"))
            S.remove(S.size()-1,1);
        if (!S.trimmed().isEmpty())
            rainRecs << S.trimmed();
    }
    fff.close();

    // check nr of col
    bool ok;
    int skip = rainRecs[1].toInt(&ok, 10) + 2; // +2 is for the titel and the number itself
    if (!ok) {
        ErrorString = "2nd line in the " + errorS + "file " +name+ " must be the number of columns";
        throw 1;
    }

    nrSeries = rainRecs.count() - skip;
    //qDebug() << "nrseries" << nrSeries << skip;
    // count records

    if (nrSeries <= 1)
    {
        ErrorString = errorS + " records <= 1, must at least have 2 rows: a begin and end time.";
        throw 1;
    }

    // initalize

    QString dirname;
    if (typ == 0) {
        RainfallSeriesMaps.clear();
        dirname = rainSatFileDir;
    }
    if (typ == 1) {
        ETSeriesMaps.clear();
        dirname = ETSatFileDir;
    }
    if (typ == 2) {
        SnowmeltSeriesMaps.clear();
        dirname = snowmeltFileDir;
    }

    double lasttime = -1;

    for(int r = 0; r < nrSeries; r++)
    {
        // initialize record structure
        rl.time = 0;
        rl.name = "";
        rl.calib = 1.0;

        // split rainfall record row with whitespace
        QStringList SL = rainRecs[r+skip].split(QRegularExpression("\\s+"), Qt::SkipEmptyParts);

        // read date time string and convert to time in seconds
        rl.time = getTimefromString(SL[0]);

        // check if filename exists
        QFileInfo fi(QDir(dirname), SL[1]);
            // asume second record is name
        if (SL.count() > 2) {
            bool ok;
            double v = toDOUBLE(SL[2],&ok);//SL[2].toDouble(&ok);
            if (ok)
                rl.calib = v;
        }

        if (!fi.exists()) {
            ErrorString = QString(errorS + " map %1 at time %2 not found. Rainfall maps must be in the rainfall directory.").arg(SL[1]).arg(SL[0]);
            throw 1;
        }
        rl.name = fi.absoluteFilePath();

        if (rl.time <= lasttime) {
            ErrorString = QString(errorS + " time (t) %1 is <= time (t-1) %2. Time must increase.").arg(rl.time).arg(RainfallSeriesMaps.last().time);
            throw 1;
        }

        // add the record to the list
        if (typ == 0) {
            RainfallSeriesMaps << rl;
            raintime << rl.time;
        }
        if (typ == 1) {
            ETSeriesMaps << rl;
            ETtime << rl.time;
        }
        if (typ == 2) {
            SnowmeltSeriesMaps << rl;
            snowmelttime << rl.time;
        }

        lasttime = rl.time;

    }

    if (typ == 0)
        nrRainfallseries = nrSeries;
    if (typ == 1)
        nrETseries = nrSeries;
    if (typ == 2)
        nrSnowmeltseries = nrSeries;

  //  for(int i = 0; i < nrSeries; i++)
  //      qDebug() << i << RainfallSeriesMaps[i].time << RainfallSeriesMaps[i].name;

    rainRecs.clear();
}
//---------------------------------------------------------------------------
// get station data from the records using ID map, or inv distance
void TWorld::GetRainfallStationData(QString name)
{
    RAIN_LIST rl;
    QFile fff(name);
    QFileInfo fi(name);
    QString S;
    QStringList Recs;
    QStringList SL;
    bool ok;
    int nrStations = 0;
    int nrSeries = 0;
    double time = 0.0;
    int header = 3;

    if (!fi.exists() || !fi.isFile())
    {
        ErrorString = "Rainfall file not found: " + name;
        throw 1;
    }

    nrRainfallseries = 0;
    RainfallSeries.clear();
    raintime.clear();
    currentRainfallrow = 0;

    // read rainfall text file
    if (!fff.open(QIODevice::ReadOnly | QIODevice::Text)) {
        ErrorString = "Rainfall file cannot be opened: " + name;
        throw 1;
    }
    while (!fff.atEnd())
    {
        S = fff.readLine();
        if (S.contains("\r\n"))
            S.remove(S.size()-2,2);
        if (S.contains("\n"))
            S.remove(S.size()-1,1);

        if (!S.trimmed().isEmpty())
            Recs << S.trimmed();
    }
    fff.close();

    bool oldformat = (Recs[0].contains(" RUU"));
    // original very old format
    if (oldformat) {
        ErrorString = "Rainfall: the old RUU rainfall file format is not longer supported.";
        throw 1;
    }

    // check first PCRaster graph format
    int count = Recs[1].toInt(&ok, 10); // nr of cols in file
    // header + second line is only one integer + third line is time,, forth etc lines are names of stations
    if (ok) {
        SL = Recs[count+2].split(QRegularExpression("\\s+"));
        // check nr of columns in file
        if (count != SL.count()) {
            ErrorString = "Rainfall file error: The nr of columns in the rainfall file does not equal the number on the second row.";
            throw 1;
        }

        //if the number of columns equals the integer then new format
        nrStations = count-1;
        // nr stations is count-1 for time as first column, -1 is for the firsst time col
    }

    // get station numbers from header, or fill in 1,2 ... n
    // needed for the ID maps, if no number assume values 1,2,3,4 etc
    stationID.clear();
    for (int i = 0; i < nrStations; i++) {
        SL = Recs[i+3].split(QRegularExpression("\\s+"));
        int tmp = SL.last().toInt(&ok, 10);
        if (ok)
            stationID << tmp;
        else
            stationID << i+1;
    }
    std::sort(stationID.begin(), stationID.end());
    //qDebug  () << "stations" << stationID;

    nrSeries = Recs.size() - nrStations - header;
    // count rainfall records
    if (nrSeries <= 1)
    {
        ErrorString = "Rainfall records <= 1, must at least have one interval with 2 rows: a begin and end time.";
        throw 1;
    }

    if (stationID.count() == 1 && SwitchIDinterpolation) {
        SwitchIDinterpolation = false;
        DEBUG("Only one rain station found, Inverse distance interpolation not done.");
    }

    if (SwitchIDinterpolation) {
        IDIpointsRC.clear();
        if (SwitchUseIDmap) {
            // read points in the IDgauge.map and check if a corresponding number exists in the rainfall file
            // allow points outside MV mask of LDD
            for(int r = 0; r < _nrRows; r++) {
                for (int c = 0; c < _nrCols; c++) {
                    if (!pcr::isMV(IDRainPoints->Drc) && IDRainPoints->Drc > 0) {
                        IDI_POINT p;
                        p.r = r;
                        p.c = c;
                        p.nr = IDRainPoints->Drc;
                        p.V = 0;
                        IDIpointsRC << p;
                    }
                }
            }

            // check if station nrs correspond to map nrs
            for (int i = 0; i < stationID.count(); i++) {
                bool found = false;

                for (int j = 0; j < IDIpointsRC.count(); j++) {
                    if (IDIpointsRC.at(j).nr == stationID.at(i))
                        found = true;
                }
                if (!found) {
                    ErrorString = "Gauge ID number(s) in IDgauge.map not present in the rainfall input file";
                    throw 1;
                }
            }
        } else {
            for (int i = 0; i < stationID.count(); i++) {
                SL = Recs[i+header].split(QRegularExpression("\\s+"));
                if (SL.count() < header)
                    break;
                IDI_POINT p;
                p.r = SL[0].toInt();
                p.c = SL[1].toInt();
                p.nr = SL[2].toInt();
                p.V = 0;
                //qDebug() << p.r << p.c << p.V;
                IDIpointsRC << p;
            }
        }
    }  else {
        // count gauge areas in the ID.map
        QList <int> tmp;
        tmp = countUnits(*RainZone);
        std::sort(tmp.begin(), tmp.end());
        tmp.removeAll(-1);          // -1 in ID.map means no rain on that area.
        if (tmp.count() > nrStations) {
            ErrorString = QString("Number of stations in rainfall file (%1) < nr of rainfall zones in ID map (%2)").arg(nrStations).arg(tmp.count());
            throw 1;
        }
        // check if record numbers are the same as in map
        if (tmp != stationID) {
            ErrorString = QString("Station numbers in rainfall file not the same as zones in the ID map");
            throw 1;
        }
    }

    for(int r = 0; r < nrSeries; r++) {
        rl.time = 0;
        rl.intensity.clear();
        rl.stationnr.clear();
        int r_ = r+nrStations+header;

        // split rainfall record row with whitespace
        QStringList SL = Recs[r_].split(QRegularExpression("\\s+"), Qt::SkipEmptyParts);

        // read date time string and convert to time in seconds
        rl.time = getTimefromString(SL[0]);
        time = rl.time;

        // check if time is increasing with next row
        if (r+1 < nrSeries) {
            QStringList SL1 = Recs[r_+1].split(QRegularExpression("\\s+"), Qt::SkipEmptyParts);
            double time1 = getTimefromString(SL1[0]);
            if (time1 < time) {
                ErrorString = QString("Time in rainfall is not increasing from row %1 to %2.").arg(r_).arg(r_+1);
                throw 1;
            }
        }

        // rainfall values in this row
        for (int i = 1; i <= nrStations; i++)
        {
            bool ok = false;
            rl.intensity << toDOUBLE(SL[i],&ok);
            if (!ok) {
                ErrorString = QString("Rainfall at time %1 has unreadable value: %2.").arg(SL[0]).arg(SL[i]);
                throw 1;
            }
            rl.stationnr << stationID.at(i-1);
        }

        RainfallSeries << rl;
        raintime << rl.time; // raintime is for easy searching where we are during the run
    }

    nrRainfallseries = RainfallSeries.size();
    Recs.clear();

    // recalculate amount to intensity
    // amount is usually a tip (0.1mm) and the time the tip was registred
    if (SwitchRainDepth) {
        for (int i = 1; i < RainfallSeries.size(); i++) {
            for (int j = 0; j < RainfallSeries[i].stationnr.size(); j++) {
                double V = RainfallSeries[i].intensity[j];
                double dt = RainfallSeries[i].time - RainfallSeries[i-1].time;
                V /= (dt/3600.0);
                RainfallSeries[i].intensity[j] = V;
                //qDebug() << j << RainfallSeries[i].intensity[j];
            }
        }
    }

    // for (int i = 0; i < RainfallSeries.size(); i++) {
    //     for (int j = 0; j < RainfallSeries[i].stationnr.size(); j++) {
    //     qDebug() << RainfallSeries[i].time << RainfallSeries[i].intensity[j];
    // }
    // }

}

void TWorld::GetRainfallMapfromStations(double currenttime)
{
    double tt = _dt/3600000.0 * PBiasCorrection; // intensity from mm/h to m/interval

    bool samerain = false;
    int next = 0;
    if (SwitchRainInterval) next = 1;
    // from time t to t+1 the rain is the rain of t

    // if time is outside records then use map with zeros
    if (currenttime < RainfallSeries[0].time || currenttime > RainfallSeries[nrRainfallseries-1].time)
    {
        //DEBUG("run time outside rainfall records");
        #pragma omp parallel for num_threads(userCores)
        FOR_ROW_COL_MV_L {
            Rain->Drc = 0;
            Rainc->Drc = 0;
            RainNet->Drc = 0;
        }}
        return;
    }

    // where are we in the series, robust search method
    int currentrow;
    auto it = std::lower_bound(raintime.begin(), raintime.end(), currenttime);
    if (it == raintime.begin())
        currentrow = 0;
    else
        currentrow = std::distance(raintime.begin(), it-1);

    if (currentrow < 0)
        currentrow = 0;

    if (currentrow == currentRainfallrow && currentrow > 0)
        samerain = true;
        // no need to change interval if these two are the same

   //qDebug() << currenttime << *it << currentrow << samerain << RainfallSeries[currentrow].intensity[0] << RainfallSeries[currentrow].time;

    // get the next map from file
    if (!samerain) {
        // fill the rain map with values of the timeinterval,
        // next is used to get the end or the beginning of a timeinterval

        if (currentrow+next <= raintime.size()) {

            if (SwitchIDinterpolation) {
                bool found = false;
                for (int j = 0; j < IDIpointsRC.size(); j++) {
                    // select the right station nr
                    for (int k = 0; k < IDIpointsRC.size(); k++) {
                    //    qDebug() << j << k << IDIpointsRC.at(j).nr << RainfallSeries[currentrow].stationnr.at(k);
                        if (IDIpointsRC.at(j).nr == RainfallSeries[currentrow + next].stationnr.at(k)) {
                            IDI_POINT p;
                            p.r = IDIpointsRC.at(j).c;
                            p.c = IDIpointsRC.at(j).r;
                            p.nr = IDIpointsRC.at(j).nr;
                            p.V = RainfallSeries[currentrow].intensity[k]*tt;
                            IDIpointsRC.replace(j,p);
                            found = true;
                        }
                    }
                }
                if (!found) {
                    ErrorString = "IDI value not found";
                    throw 1;
                }

                IDInterpolation();
            } else {
                // make a map with new value for each rainfall zone
                #pragma omp parallel for num_threads(userCores)
                FOR_ROW_COL_MV_L {
                    double value = -1;
                    for (int k = 0; k < stationID.size(); k++) {
                        if (static_cast <int>(RainZone->Drc) == RainfallSeries[currentrow].stationnr.at(k))
                            value = RainfallSeries[currentrow + next].intensity[k]*tt;
                    }
                    if (value == -1) {
                        ErrorString = QString("rainzone ID found in map that does not exist in rainfall file %1.").arg(RainZone->Drc);
                        DEBUG(ErrorString);
                        continue;
                        //throw 1;
                    }
                    Rain->Drc = value; //rain in m per timestep
                    if (Rain->Drc > 0)
                        rainStarted = true;
                }}
            }
        } else {
            Fill(*Rain, 0.0);
        }
    } // !samerain

    #pragma omp parallel for num_threads(userCores)
    FOR_ROW_COL_MV_L {
        Rainc->Drc = Rain->Drc * _dx/DX->Drc;
        // correction for slope dx/DX, water spreads out over larger area
        RainCumFlat->Drc += Rain->Drc;
        // cumulative rainfall
        RainCumInt->Drc += Rainc->Drc;
        // cumulative rainfall corrected for slope, used in interception, in m
        // can be reset to zero when ETa active and canopy dries out
        if (Rain->Drc > 5.0/3600000*_dt) // > 5 mm/h =5/3600000 *_dt  m per timestep
            RainCumCrust->Drc += Rainc->Drc;
        // cumulative rainfall for crusting larger than 5 mm/h (Boiffin)

        // cumulative rainfall corrected for slope, used in crusting, in m
        RainNet->Drc = Rainc->Drc;
        // net rainfall in case of interception
    }}

    currentRainfallrow = currentrow;

    // find start time of rainfall, for flood peak and rain peak
    if (rainStarted && RainstartTime == -1)
        RainstartTime = time;


}
//---------------------------------------------------------------------------
// find where we are in thne rainfall series (timestep), read the intensities
// and return as map based on id.map or inv dist interpolation
void TWorld::GetRainfallMapfromStations1(double currenttime)
{
    double tt = _dt/3600000.0 * PBiasCorrection; // intensity from mm/h to m/interval

    bool samerain = false;
    int next = SwitchRainInterval ? 1.0 : 0.0;
    // from time t to t+1 the rain is the rain of t

    // if time is outside records then use map with zeros
    if (currenttime < RainfallSeries[0].time || currenttime > RainfallSeries[nrRainfallseries-1].time) {
        #pragma omp parallel for num_threads(userCores)
        FOR_ROW_COL_MV_L {
            Rain->Drc = 0;
            Rainc->Drc = 0;
            RainNet->Drc = 0;
        }}
        return;
    }

    // where are we in the series, robust search method
    int currentrow;
    auto it = std::lower_bound(raintime.begin(), raintime.end(), currenttime);
    if (it == raintime.begin())
        currentrow = 0;
    else
        currentrow = std::distance(raintime.begin(), it-1);

    if (currentrow < 0)
        currentrow = 0;

    if (currentrow == currentRainfallrow && currentrow > 0)
        samerain = true;
        // no need to change interval if these two are the same


    // get the next map from file
    if (!samerain) {
        // fill the rain map with values of the timeinterval,
        // next is used to get the end or the beginning of a timeinterval

        if (currentrow+next <= raintime.size()) {

            if (SwitchIDinterpolation) {
                bool found = false;
                for (int j = 0; j < IDIpointsRC.size(); j++) {
                    // select the right station nr
                    for (int k = 0; k < IDIpointsRC.size(); k++) {
                    //    qDebug() << j << k << IDIpointsRC.at(j).nr << RainfallSeries[currentrow].stationnr.at(k);
                        if (IDIpointsRC.at(j).nr == RainfallSeries[currentrow + next].stationnr.at(k)) {
                            IDI_POINT p;
                            p.r = IDIpointsRC.at(j).c;
                            p.c = IDIpointsRC.at(j).r;
                            p.nr = IDIpointsRC.at(j).nr;
                            p.V = RainfallSeries[currentrow].intensity[k]*tt;
                            IDIpointsRC.replace(j,p);
                            found = true;
                        }
                    }
                }
                if (!found) {
                    ErrorString = "IDI value not found";
                    throw 1;
                }

                IDInterpolation();
            } else {
                // make a map with new value for each rainfall zone
                // make a map with new value for each rainfall zone
                #pragma omp parallel for num_threads(userCores)
                FOR_ROW_COL_MV_L {
                    double value = -999;
                    for (int k = 0; k < stationID.size(); k++) {
                        if (static_cast <int>(RainZone->Drc) == RainfallSeries[currentrow].stationnr.at(k))
                            value = RainfallSeries[currentrow + next].intensity[k]*tt;
                    }
                    if (value == -999) {
                        ErrorString = QString("rainzone ID found in map that does not exist in rainfall file %1.").arg(RainZone->Drc);
                        DEBUG(ErrorString);
                        continue;
                        //throw 1;
                    }
                    Rain->Drc = value; //rain in m per timestep
                    if (Rain->Drc > 0)
                        rainStarted = true;
                }}
            }
        } else {
            Fill(*Rain, 0.0);
        }
    } // !samerain

    #pragma omp parallel for num_threads(userCores)
    FOR_ROW_COL_MV_L {
        Rainc->Drc = Rain->Drc * _dx/DX->Drc;
        // correction for slope dx/DX, water spreads out over larger area
        RainCumFlat->Drc += Rain->Drc;
        // cumulative rainfall
        RainCumInt->Drc += Rainc->Drc;
        // cumulative rainfall corrected for slope, used in interception, in m
        // can be reset to zero when ETa active and canopy dries out
        if (Rain->Drc > 5.0/3600000*_dt) // > 5 mm/h =5/3600000 *_dt  m per timestep
            RainCumCrust->Drc += Rainc->Drc;
        // cumulative rainfall for crusting larger than 5 mm/h (Boiffin)

        // cumulative rainfall corrected for slope, used in crusting, in m
        RainNet->Drc = Rainc->Drc;
        // net rainfall in case of interception
    }}

    currentRainfallrow = currentrow;

    // find start time of rainfall, for flood peak and rain peak
    if (rainStarted && RainstartTime == -1)
        RainstartTime = time;

}
//---------------------------------------------------------------------------
// get record with current time in seconds and give back map
void TWorld::GetRainfallMapfromSat(double currenttime)
{
    double tt = _dt/3600000.0 * PBiasCorrection; // mm/h to m -> mm/h = mm X/3600*_dt -> X*0.0001
    bool samerain = false;
    int next = 0;
    if (SwitchRainInterval) next = 1;
    // NOTE: from time t to t+1 the rain is the rain of t
    // where are we in the series ?

    // if time is outside records then use map with zeros
    if (currenttime < RainfallSeriesMaps[0].time || currenttime > RainfallSeriesMaps[nrRainfallseries-1].time) {
        DEBUG("run time outside rainfall records");
        #pragma omp parallel for num_threads(userCores)
        FOR_ROW_COL_MV_L {
            Rain->Drc = 0;
            RainNet->Drc = 0;
            Rainc->Drc = 0;
        }}
        return;
    }

    int currentrow;
    auto it = std::lower_bound(raintime.begin(), raintime.end(), currenttime);
    if (it == raintime.begin())
        currentrow = 0;
    else
        currentrow = std::distance(raintime.begin(), it-1);

    if (currentrow == currentRainfallrow && currentrow > 0)
        samerain = true;

    //bool SwitchdoRainAverage = false;
    // get the next map from file
    if (!samerain) {
        if (currentrow+next <= RainfallSeriesMaps.size()) {
            // create an empty map and read the file
            auto _M = std::unique_ptr<cTMap>(new cTMap(readRaster(RainfallSeriesMaps[currentrow].name)));
            //  cTMap *_M = new cTMap(readRaster(RainfallSeriesMaps[currentrow].name));
            double calibration = RainfallSeriesMaps[currentrow].calib;

            if (_M->nrCols() != _nrCols || _M->nrRows() != _nrRows) {
                ErrorString = "Nr of rows or Cols in the rainfall map does not match the database";
                throw 1;
            }

            #pragma omp parallel for num_threads(userCores)
            FOR_ROW_COL_MV_L {
                double rain_ = 0;

                if (pcr::isMV(_M->Drc)) {
                    QString sr, sc;
                    sr.setNum(r); sc.setNum(c);
                    ErrorString = "Missing value at row="+sr+" and col="+sc+" in map: "+RainfallSeriesMaps[currentrow].name;
                } else
                    rain_ = _M->Drc * tt; // * RainfallSeriesMaps[currentrow].calib;

                if (rain_ < 0)
                    rain_ = 0;
                if (rain_ > 0)
                    rainStarted = true;
            //    if (!SwitchdoRainAverage)
                    Rain->Drc= rain_ * calibration;
             //   else
            //        tma->Drc = rain_ * calibration;
            }}

            // if (SwitchdoRainAverage) {
            //     double avg = mapAverage(*tma);
            //     #pragma omp parallel for num_threads(userCores)
            //     FOR_ROW_COL_MV_L {
            //         Rain->Drc = avg;
            //     }}
            // }
        } else {
            Fill(*Rain, 0.0);
        }
    } //samerain

    #pragma omp parallel for num_threads(userCores)
    FOR_ROW_COL_MV_L {
        Rainc->Drc = Rain->Drc * _dx/DX->Drc;
        // correction for slope dx/DX, water spreads out over larger area
        RainCumFlat->Drc += Rain->Drc;
        // cumulative rainfall
        RainCumInt->Drc += Rainc->Drc;
        // cumulative rainfall corrected for slope, used in interception, can be set to zero
        if (Rain->Drc * 3600000/_dt > 5.0)
            RainCumCrust->Drc += Rainc->Drc;
        // cumulative rainfall for crusting larger than 5 mm/h (Boiffin)

        RainNet->Drc = Rainc->Drc;
        // net rainfall in case of interception
    }}

    currentRainfallrow = currentrow;

    if (rainStarted && RainstartTime == -1)
        RainstartTime = time;

}

//---------------------------------------------------------------------------
// not used
double TWorld::getmaxRainfall()
{
    double maxv = 0;
    double avg = 0;
    double tt = _dt/3600000.0;
    if (SwitchRainfallSatellite) {
        for (int i = 0; i < nrRainfallseries-1; i++) {
            auto _M = std::unique_ptr<cTMap>(new cTMap(readRaster(RainfallSeriesMaps[i].name)));
            avg = MapTotal(*_M)/nrCells;
            maxv = qMax(avg, maxv);
        }
    } else {
        avg = 0;
        for (int i = 0; i < nrRainfallseries-1; i++) {
            for (int j = 0; j < RainfallSeries[i].intensity.size(); j++)
                avg = avg + RainfallSeries[i].intensity[j]*tt;
        }
        maxv = qMax(maxv, avg);
    }
    return (maxv);
}
//---------------------------------------------------------------------------
// go from ddd:mmmm string to seconds double
double TWorld::getTimefromString(QString sss)
{
    double day = 0;
    double min = 0;
    bool ok;

    QStringList DHM = sss.split(QRegularExpression(":"));
    if (DHM.count() == 2) {
        day = toDOUBLE(DHM[0],&ok); //DHM.at(0).toDouble(&ok);
        min = toDOUBLE(DHM[1],&ok); //DHM.at(1).toDouble(&ok);
    } else
        min = toDOUBLE(sss,&ok); //sss.toDouble(&ok); // if no ":" char assume everything is minutes

    if (!ok) {
        ErrorString = QString("Unreadable value in time series record: %1").arg(sss);
        throw 1;
    }

    if (SwitchEventbased) {
        return(min*60.0); // ignore days
    }
    //qDebug() <<" gtfs" << (day-1)*1440.0+min;
    return(double ((day-1)*86400.0+min*60.0));
}
//---------------------------------------------------------------------------
void TWorld::IDInterpolation()
{
    #pragma omp parallel for collapse(2) num_threads(userCores)
    for(int r = 0; r < _nrRows; r++) {
        for (int c = 0; c < _nrCols; c++) {
            double w_total = 0.0;
            double val_total = 0.0;

            for(int i = 0; i < IDIpointsRC.size(); i++)
            {
                int rr = IDIpointsRC.at(i).r;
                int rc = IDIpointsRC.at(i).c;

                if (rr >= 0 && rr < _nrRows && rc >= 0 && rc < _nrCols) {
                    //calc distance factor
                    double dx = (r-rr) * _dx;
                    double dy = (c-rc) * _dx;

                    if(dx == 0 && dy == 0) {
                        val_total = IDIpointsRC.at(i).V;
                        w_total = 1.0;
                    } else {

                        double distancew = qSqrt(dx*dx + dy*dy);
                        if (rainIDIfactor > 1)
                            distancew = std::pow(distancew,rainIDIfactor);

                        w_total += 1.0/distancew;
                        val_total += IDIpointsRC.at(i).V * 1.0/distancew;

                    }
                }
            }

            if (!pcr::isMV(Rain->Drc)) {
                //if(w_total > 0.0)
                    Rain->Drc = val_total/w_total;
                //else
                  //  Rain->Drc = 0.0;
            }
        }
    }
}


/*
 * TRIAL
 * void TWorld::GetStationMeteoData(QString name, int typ)
{
    RAIN_LIST rl;
    QFile fff(name);
    QFileInfo fi(name);
    QString S;
    QStringList Recs;
    QStringList SL;
    bool ok;
    int nrStations = 0;
    int nrSeries = 0;
    double time = 0.0;
    int header = 3;
    QString errorS = "Rainfall";
    if (typ == 1) errorS = "Evaporation";
    if (typ == 2) errorS = "Snowmelt";

    if (typ == 0) {
        nrRainfallseries = 0;
        RainfallSeries.clear();
        raintime.clear();
        currentRainfallrow = 0;
    }
    if (typ == 1) {
        nrETseries = 0;
        ETSeries.clear();
        ETtime.clear();
        currentETrow = 0;
    }

    if (typ == 2) {
        nrSnowmeltseries = 0;
        SnowmeltSeries.clear();
        snowmelttime.clear();
        currentSnowmeltrow = 0;
    }

    if (!fi.exists() || !fi.isFile())
    {
        ErrorString = errorS + " file not found: " + name;
        throw 1;
    }

    if (!fff.open(QIODevice::ReadOnly | QIODevice::Text)) {
        ErrorString = errorS + " file cannot be opened: " + name;
        throw 1;
    }

    // read everything as strings, skip empty lines
    while (!fff.atEnd())
    {
        S = fff.readLine();
        if (S.contains("\r\n"))
            S.remove(S.size()-2,2);
        if (S.contains("\n"))
            S.remove(S.size()-1,1);

        if (!S.trimmed().isEmpty())
            Recs << S.trimmed();
    }
    fff.close();

    bool oldformat = (Recs[0].contains(" RUU"));
    // original very old format
    if (oldformat) {
        ErrorString = "The old RUU file format is not longer supported.";
        throw 1;
    }

    // check first if PCRaster graph format is present: header, number of vars, columns equal vars
    int count = Recs[1].toInt(&ok, 10);
    // header + second line is only an integer
    if (ok) {
        SL = Recs[count+2].split(QRegularExpression("\\s+"));
        // check nr of columns in file
        if (count != SL.count()) {
            ErrorString = errorS + " file error: The nr of columns in the rainfall file does not equal the number on the second row.";
            throw 1;
        }

        nrStations = count-1;
        // nr stations is count-1 for time as first column (the firsst time col is time)
    }

    // get station numbers from header, or fill in 1,2 ... n
    // needed for the ID maps, if no number assume values 1,2,3,4 etc
    stationID.clear();
    for (int i = 0; i < nrStations; i++) {
        SL = Recs[i + header].split(QRegularExpression("\\s+"));
        int tmp = SL.last().toInt(&ok, 10);
        if (ok)
            stationID << tmp; // int found
        else
            stationID << i+1; //1,2,3...
    }

    // count gauge areas in the ID.map
    QList <int> tmp;
    if (typ == 0)
        tmp = countUnits(*RainZone);
    if (typ == 1)
        tmp = countUnits(*ETZone);
    if (typ == 2)
        tmp = countUnits(*SnowZone);
    tmp.removeAll(-1);          // -1 in ID.map means no rain on that area.
    int nrmap = tmp.count();
    if (nrmap > nrStations) {
        ErrorString = QString("Number of stations in the " + errorS + " file (%1) < nr of snowmelt zones in ID map (%2)").arg(nrStations).arg(nrmap);
        throw 1;
    }

    nrSeries = Recs.size() - nrStations - header;
    // count rainfall or snowmelt records

    if (nrSeries <= 1)
    {
        ErrorString = errorS + " records <= 1, must at least have one interval with 2 rows: a begin and end time.";
        throw 1;
    }

    for(int r = 0; r < nrSeries; r++)
    {
        // initialize rainfall record structure
        rl.time = 0;
        rl.intensity.clear();
        int r_ = r+nrStations+header;

        // split snowmelt record row with whitespace
        QStringList SL = Recs[r_].split(QRegularExpression("\\s+"), Qt::SkipEmptyParts);

        // read date time string and convert to time in SECONDS
        rl.time = getTimefromString(SL[0]);
        time = rl.time;

        // check is time is increasing with next row
        if (r+1 < nrSeries) {
            QStringList SL1 = Recs[r_+1].split(QRegularExpression("\\s+"), Qt::SkipEmptyParts);
            int time1 = getTimefromString(SL1[0]);
            if (time1 < time) {
                ErrorString = QString("Time in snowmelt records is not increasing from row %1 to %2. Check your file!").arg(r_).arg(r_+1);
                throw 1;
            }
        }

         // meteo values in this row
        for (int i = 1; i <= nrStations; i++) {
            bool ok = false;
            rl.intensity << toDOUBLE(SL[i],&ok);
            if (!ok)
            {
                ErrorString = QString("Snowmelt records at time %1 has unreadable value: %2.").arg(SL[0]).arg(SL[i]);
                throw 1;
            }
        }
        if (typ == 0) {
            RainfallSeries << rl;
            raintime << rl.time;
            nrRainfallseries = SnowmeltSeries.size();
        }
        if (typ == 1) {
            ETSeries << rl;
            ETtime << rl.time;
            nrETseries = SnowmeltSeries.size();
        }
        if (typ == 2) {
            SnowmeltSeries << rl;
            snowmelttime << rl.time;
            nrSnowmeltseries = SnowmeltSeries.size();
        }
    }

    Recs.clear();

    // recalculate amount to intensity
    // amount is usually a tip (0.1mm) and the time the tip was registred
    if (SwitchRainDepth) {
        for (int i = 1; i < RainfallSeries.size(); i++) {
            for (int j = 0; j < RainfallSeries[i].stationnr.size(); j++) {
                double V = RainfallSeries[i].intensity[j];
                double d = RainfallSeries[i].time - RainfallSeries[i-1].time;
                V /= (_dt/3600.0);
                RainfallSeries[i].intensity[j] = V;
                //qDebug() << j << RainfallSeries[i].intensity[j];
            }
        }
    }
    if (SwitchSnowDepth) {
        for (int i = 1; i < SnowmeltSeries.size(); i++) {
            for (int j = 0; j < SnowmeltSeries[i].stationnr.size(); j++) {
                double V = SnowmeltSeries[i].intensity[j];
                double dt = SnowmeltSeries[i].time - SnowmeltSeries[i-1].time;
                V /= (dt/3600.0);
                SnowmeltSeries[i].intensity[j] = V;
                //qDebug() << j << SnowmeltSeries[i].intensity[j];
            }
        }
    }
}
*/
