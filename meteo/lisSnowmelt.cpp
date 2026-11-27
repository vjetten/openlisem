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

/*!
  \file lisSnowmelt.cpp
  \brief Get snowmelt adta and make a map. Snowmelt is like rainfall, melt intensities

functions: \n
- void TWorld::SnowmeltMap(void) \n
 */

#include <memory>
#include "io.h"
#include "model.h"
#include "operation.h"

//---------------------------------------------------------------------------
void TWorld::GetSnowmeltStationData(QString name)
{
    RAIN_LIST rl;
    QFile fff(name);
    QFileInfo fi(name);
    QString S;
    QStringList snowRecs;
    QStringList SL;
    bool ok;
    int nrStations = 0;
    int nrSeries = 0;
    int skiprows = 0;
    double time = 0.0;
    bool oldformat = true;

    if (!fi.exists() || !fi.isFile())
    {
        ErrorString = "SnowMelt file not found: " + name;
        throw 1;
    }

    nrSnowmeltseries = 0;
    SnowmeltSeries.clear();
    snowmelttime.clear();
    currentSnowmeltrow = 0;

    if (!fff.open(QIODevice::ReadOnly | QIODevice::Text)) {
        ErrorString = "Snowmelt file cannot be opened: " + name;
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
            snowRecs << S.trimmed();
    }
    fff.close();

    oldformat = (snowRecs[0].contains(" RUU"));
    // original very old format
    if (oldformat) {
        ErrorString = "The old RUU file format is not longer supported.";
        throw 1;
    }

    // check first if PCRaster graph format is present: header, number of vars, columns equal vars
    int count = snowRecs[1].toInt(&ok, 10);
    // header + second line is only an integer
    if (ok) {
        SL = snowRecs[count+2].split(QRegularExpression("\\s+"));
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
        SL = snowRecs[i+3].split(QRegularExpression("\\s+"));
        int tmp = SL.last().toInt(&ok, 10);
        if (ok)
            stationID << tmp;
        else
            stationID << i+1;
    }
   // qDebug() << "stations" << stationID;

    if (stationID.count() == 1) {
        SwitchIDinterpolation = false;
        DEBUG("Only one snowmelt station found, Inverse distance interpolation not done.");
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
                SL = snowRecs[i+3].split(QRegularExpression("\\s+"));
                if (SL.count() < 3)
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
        tmp = countUnits(*SnowZone);
        tmp.removeAll(-1);          // -1 in ID.map means no rain on that area.
        int nrmap = tmp.count();
        if (nrmap > nrStations) {
            ErrorString = QString("Number of stations in rainfall file (%1) < nr of snowmelt zones in ID map (%2)").arg(nrStations).arg(nrmap);
            throw 1;
        }
    }

    nrSeries = snowRecs.size() - nrStations - 3;
    // count rainfall or snowmelt records

    if (nrSeries <= 1)
    {
        ErrorString = "Snowmelt records <= 1, must at least have one interval with 2 rows: a begin and end time.";
        throw 1;
    }

    for(int r = 0; r < nrSeries; r++)
    {
        // initialize rainfall record structure
        rl.time = 0;
        rl.intensity.clear();
        int r_ = r+nrStations+3;

        // split snowmelt record row with whitespace
        QStringList SL = snowRecs[r_].split(QRegularExpression("\\s+"), Qt::SkipEmptyParts);

        // read date time string and convert to time in seconds
        rl.time = getTimefromString(SL[0]);
        time = rl.time;

        // check is time is increasing with next row
        if (r+1 < nrSeries) {
            QStringList SL1 = snowRecs[r_+1].split(QRegularExpression("\\s+"), Qt::SkipEmptyParts);
            int time1 = getTimefromString(SL1[0]);
            if (time1 < time) {
                ErrorString = QString("Time in snowmelt records is not increasing from row %1 to %2. Check your file!").arg(r_).arg(r_+1);
                throw 1;
            }
        }

         // snowmelt values in this row
        for (int i = 1; i <= nrStations; i++)
        {
            bool ok = false;
            rl.intensity << toDOUBLE(SL[i],&ok);//SL[i].toDouble(&ok);
            if (!ok)
            {
                ErrorString = QString("Snowmelt records at time %1 has unreadable value: %2.").arg(SL[0]).arg(SL[i]);
                throw 1;
            }
        }
        SnowmeltSeries << rl;
        snowmelttime << rl.time; // raintime is for easy searching where we are during the run
    }

    nrSnowmeltseries = SnowmeltSeries.size();
    snowRecs.clear();

    // recalculate amount to intensity
    // amount is usually a tip (0.1mm) and the time the tip was registred
    if (SwitchSnowDepth) {
        for (int i = 1; i < SnowmeltSeries.size(); i++) {
            for (int j = 0; j < SnowmeltSeries[i].stationnr.size(); j++) {
                double V = SnowmeltSeries[i].intensity[j];
                double dt = SnowmeltSeries[i].time - RainfallSeries[i-1].time;
                V /= (dt/3600.0);
                SnowmeltSeries[i].intensity[j] = V;
                //qDebug() << j << SnowmeltSeries[i].intensity[j];
            }
        }
    }
}
//---------------------------------------------------------------------------
void TWorld::GetSnowmeltMapfromStations(double currenttime)
{
    double tt = _dt/3600000.0 * PBiasCorrection; // intensity from mm/h to m/interval

    bool same = false;
    int next = SwitchSnowInterval ? 1.0 : 0.0;
    // from time t to t+1 the rain is the rain of t

    // if time is outside records then use map with zeros
    if (currenttime < SnowmeltSeries[0].time || currenttime > SnowmeltSeries[nrSnowmeltseries-1].time) {
        #pragma omp parallel for num_threads(userCores)
        FOR_ROW_COL_MV_L {
            Snowmelt->Drc = 0;
        }}
        return;
    }

    // find current record
    int currentrow;
    auto it = std::lower_bound(snowmelttime.begin(), snowmelttime.end(), currenttime);
    if (it == snowmelttime.begin())
        currentrow = 0;
    else
        currentrow = std::distance(snowmelttime.begin(), it-1);

    if (currentrow == currentSnowmeltrow && currentrow > 0)
        same = true;

    // get the next map from file
    if (!same) {
        // fill the snow map with values of the timeinterval,
        // next is used to get the end or the beginning of a timeinterval

        if (currentrow+next <= snowmelttime.size()) {
            /*
            if (SwitchIDinterpolation) {
                bool found = false;
                for (int j = 0; j < IDIpointsRC.size(); j++) {
                    // select the right station nr
                    for (int k = 0; k < IDIpointsRC.size(); k++) {
                    //    qDebug() << j << k << IDIpointsRC.at(j).nr << RainfallSeries[currentrow].stationnr.at(k);
                        if (IDIpointsRC.at(j).nr == SnowmeltSeries[currentrow + next].stationnr.at(k)) {
                            IDI_POINT p;
                            p.r = IDIpointsRC.at(j).c;
                            p.c = IDIpointsRC.at(j).r;
                            p.nr = IDIpointsRC.at(j).nr;
                            p.V = SnowmeltSeries[currentrow].intensity[k]*tt;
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
                */
                // make a map with new value for each rainfall zone
                #pragma omp parallel for num_threads(userCores)
                FOR_ROW_COL_MV_L {
                    double value = -1;
                    for (int k = 0; k < stationID.size(); k++) {
                        if (static_cast <int>(SnowmeltZone->Drc) == SnowmeltSeries[currentrow].stationnr.at(k))
                            value = SnowmeltSeries[currentrow + next].intensity[k]*tt;
                    }
                    if (value == -1) {
                        ErrorString = QString("Snowmelt ID found in map that does not exist in snowmelt file %1.").arg(RainZone->Drc);
                        DEBUG(ErrorString);
                        continue;
                        //throw 1;
                    }
                    Snowmelt->Drc = value; //rain in m per timestep
                    if (Snowmelt->Drc > 0)
                        rainStarted = true;
                }}
            //}
        } else {
            Fill(*Snowmelt, 0.0);
        }
    } // !same

    currentSnowmeltrow = currentrow;
}
//---------------------------------------------------------------------------
