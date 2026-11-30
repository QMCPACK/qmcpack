//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include <cstring>
#include <iterator>
#include <regex>
#include <string>

#include "SimpleParser.h"
#include <algorithm>

namespace
{
template<typename Append>
bool readLogicalLine(std::istream& fp, Append append)
{
  // not initializing this risks in undefined behavior in the case of empty input since
  // anything including \n or ; could be in this.
  char ch = '\0';
  while (fp.get(ch) && !(ch == '\n' || ch == ';'))
  {
    if (ch == '\\') // line continuation character
    {
      // check if backslash is followed by a newline
      fp.get(ch);
      if (ch == '\n')
      {
        // backslash followed by newline, do nothing
      }
      else
      {
        // backslash not followed by newline
        append('\\');
        append(ch);
      }
    }
    else
    {
      append(ch);
    }
  }
  return ch == '\n' || ch == ';';
}
} // namespace

char* readLine(char* s, int max, std::istream& fp)
{
  int i               = 0;
  const bool complete = readLogicalLine(fp, [&](char ch) {
    if (max > 0 && i < max - 1)
      s[i++] = ch;
  });
  if (max > 0)
    s[i] = '\0';
  return complete ? s : nullptr;
}


// NOTE that it only adds strings
unsigned parsewords(const char* inbuf, std::vector<std::string>& slist, const std::string& extra_tokens /* = "" */)
{
  std::string token = "=, \t\n\"";
  token.append(extra_tokens);

  std::string tmpstr(inbuf);
  slist.clear();
  int num      = 0;
  char* tokenp = strtok(tmpstr.data(), token.c_str());
  while (tokenp && tokenp[0] != '#')
  {
    num++;
    slist.push_back(std::string(tokenp));
    tokenp = strtok(nullptr, token.c_str());
  }
  return num;
}

unsigned parsewords(const char* inbuf, std::list<std::string>& slist)
{
  const char* token = "=, \t\n";
  std::string tmpstr(inbuf);
  slist.clear();
  unsigned num = 0;
  char* tokenp = strtok(tmpstr.data(), token);
  while (tokenp && tokenp[0] != '#')
  {
    num++;
    slist.push_back(std::string(tokenp));
    tokenp = strtok(nullptr, token);
  }
  return num;
}

int getwords(std::vector<std::string>& slist, std::istream& fp, std::string& aline)
{
  std::string line;
  if (readLogicalLine(fp, [&](char ch) { line += ch; }))
  {
    aline = std::move(line);
    return parsewords(aline.c_str(), slist);
  }
  else
    return -1;
}

/* dummy argument present so function's type signature can be distinguished
   from previous function */

int getwords(std::vector<std::string>& slist,
             std::istream& fp,
             int dummy /* = 0*/,
             const std::string& extra_tokens /* ="" */)
{
  std::string line;
  if (readLogicalLine(fp, [&](char ch) { line += ch; }))
    return parsewords(line.c_str(), slist, extra_tokens);
  else
    return -1;
}

// Variation of getwords that splits merged numbers due to fortran fixed format
// Handles unambiguous cases with minus signs only "123-456" -> "123 -456"
int getwordsWithMergedNumbers(std::vector<std::string>& slist,
                              std::istream& fp,
                              int dummy /* = 0*/,
                              const std::string& extra_tokens /* ="" */)
{
  std::string line;
  if (readLogicalLine(fp, [&](char ch) { line += ch; }))
  {
    std::regex dash("-");
    const std::string space_dash(" -");
    std::string unmerged = std::regex_replace(line, dash, space_dash, std::regex_constants::format_default);
    return parsewords(unmerged.c_str(), slist, extra_tokens);
  }
  else
  {
    return -1;
  }
}


/* \fn
int getwords(std::vector<std::string>& slist,std::istream& fpos, const char* field, const char* terminate)
* \param slist, input strings between <field> </field>
* \param fpos   std::istream
* \param field  <filed> data </field>
* \param terminate std::string to stop searching
*/

int getwords(std::vector<std::string>& slist, std::istream& fpos, const char* field, const char* terminate)
{
  slist.clear();
  const std::string end_key = std::string("</") + field + ">";

  std::vector<std::string> vlist;
  while (true)
  {
    const int count = getwords(vlist, fpos);
    if (count < 0)
      throw std::runtime_error("Unexpected end of input while looking for " + end_key);
    if (count == 0)
      continue;
    if (vlist[0] == terminate || vlist[0] == end_key)
      break;
    slist.insert(slist.end(), std::make_move_iterator(vlist.begin()), std::make_move_iterator(vlist.end()));
  };
  return slist.size();
}
