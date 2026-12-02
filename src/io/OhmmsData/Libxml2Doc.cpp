//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Raymond Clay III, j.k.rofling@gmail.com, Lawrence Livermore National Laboratory
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include "Libxml2Doc.h"
#include "Utilities/Timer.h"
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>

OhmmsXPathObject::OhmmsXPathObject() : NumObjects(0), result(NULL), m_context(NULL) {}

OhmmsXPathObject::OhmmsXPathObject(const char* expression, xmlXPathContextPtr context)
    : NumObjects(0), result(NULL), m_context(NULL)
{ put(expression, context); }

OhmmsXPathObject::OhmmsXPathObject(const char* expression, xmlNodePtr cur)
    : NumObjects(0), result(NULL), m_context(NULL)
{
  std::unique_ptr<xmlXPathContext, decltype(&xmlXPathFreeContext)> context(xmlXPathNewContext(cur->doc),
                                                                           xmlXPathFreeContext);
  if (!context)
    throw std::runtime_error("Could not create XPath context");
  context->node = cur;

  if (expression[0] == '.')
    put(expression, context.get());
  else
  {
    const std::string local = std::string(".") + expression;
    put(local.c_str(), context.get());
  }
  m_context = context.release();
}

OhmmsXPathObject::~OhmmsXPathObject()
{
  if (result != NULL)
  {
    xmlXPathFreeObject(result);
  }

  if (m_context != NULL)
  {
    xmlXPathFreeContext(m_context);
  }
}

void OhmmsXPathObject::put(const char* expression, xmlXPathContextPtr context)
{
  auto* evaluated = xmlXPathEvalExpression((const xmlChar*)expression, context);
  if (!evaluated)
    throw std::runtime_error(std::string("Could not evaluate XPath expression: ") + expression);
  if (result != NULL)
    xmlXPathFreeObject(result);
  result = evaluated;
  if (xmlXPathNodeSetIsEmpty(result->nodesetval))
  {
    NumObjects = 0;
  }
  else
  {
    NumObjects = result->nodesetval->nodeNr;
  }
}


Libxml2Document::Libxml2Document() : m_doc(NULL), m_root(NULL), m_context(NULL) {}

Libxml2Document::Libxml2Document(const std::string& xmlfile) : m_doc(NULL), m_root(NULL), m_context(NULL)
{ parse(xmlfile); }

Libxml2Document::~Libxml2Document()
{
  if (m_context != NULL)
    xmlXPathFreeContext(m_context);
  if (m_doc != NULL)
    xmlFreeDoc(m_doc);
}

void Libxml2Document::newDoc(const std::string& rootName)
{
  m_doc  = xmlNewDoc(BAD_CAST "1.0");
  m_root = xmlNewNode(NULL, BAD_CAST rootName.c_str());
  xmlDocSetRootElement(m_doc, m_root);
}

xmlXPathContextPtr Libxml2Document::getXPathContext()
{
  if (m_context == NULL && m_doc != NULL)
  {
    m_context = xmlXPathNewContext(m_doc);
  }
  return m_context;
}

void Libxml2Document::dump(const std::string& newxml) { xmlSaveFormatFile(newxml.c_str(), m_doc, 1); }

void Libxml2Document::addChild(xmlNodePtr newnode)
{
  xmlKeepBlanksDefault(1);
  xmlAddChild(m_root, newnode);
}

void Libxml2Document::addChild(const std::string& expression, xmlNodePtr newnode)
{
  xmlXPathContextPtr acontext = getXPathContext();
  OhmmsXPathObject res(expression.c_str(), acontext);
  if (res.size())
  {
    xmlAddChild(res[0], newnode);
  }
}

xmlNodePtr Libxml2Document::addChild(xmlNodePtr parent, const std::string& nodeName)
{
  xmlNodePtr node = xmlNewChild(parent, NULL, BAD_CAST nodeName.c_str(), NULL);
  return node;
}


#if defined(HAVE_MPI2)
/** this parse function uses MPI_Bcast but is not used for the moment */
bool Libxml2Document::parse(const std::string& xmlfile)
{
  if (m_doc != NULL)
    xmlFreeDoc(m_doc);
  qmcplusplus::Timer aClock;
  int length = 0;
  std::string buffer;
  aClock.restart();
  if (OHMMS::Controller->master())
  {
    std::ifstream is(xmlfile.c_str());
    // get length of file:
    is.seekg(0, std::ios::end);
    length = is.tellg();
    is.seekg(0, std::ios::beg);
    // allocate memory:
    buffer.resize(length);
    // read data as a block:
    is.read(buffer.data(), length);
    is.close();
  }
  MPI_Bcast(&length, 1, MPI_INT, 0, OHMMS::Controller->getID());
  OHMMS::Controller->barrier();
  if (!(OHMMS::Controller->master()))
  {
    buffer.resize(length);
  }
  MPI_Bcast(buffer.data(), length, MPI_CHAR, 0, OHMMS::Controller->getID());
  m_doc = xmlParseMemory(buffer.data(), length);
  buffer.clear();
  qmcplusplus::app_log() << " Parsing " << xmlfile << " : " << aClock.elapsed() << " seconds " << std::endl;
  if (m_doc == NULL)
  {
    return false;
  }
  m_root = xmlDocGetRootElement(m_doc);
  if (m_root == NULL)
  {
    return false;
  }
  InFileRoot = std::string(xmlfile, 0, xmlfile.size() - 4);
  return true;
}
#else
bool Libxml2Document::parse(const std::string& xmlfile)
{
  if (m_doc != NULL)
    xmlFreeDoc(m_doc);

  // read xml document w/o memory limits
  // note that XML_PARSE_HUGE is part of an enum in libxml2
  // it is only available in libxml 2.7+
  m_doc = xmlReadFile(xmlfile.c_str(), NULL, XML_PARSE_HUGE);
  //m_doc = xmlParseFile(xmlfile.c_str());

  if (m_doc == NULL)
  {
    return false;
  }
  m_root = xmlDocGetRootElement(m_doc);
  if (m_root == NULL)
  {
    return false;
  }
  InFileRoot = std::string(xmlfile, 0, xmlfile.size() - 4);
  return true;
}

bool Libxml2Document::parseFromString(const std::string_view data)
{
  if (m_doc != NULL)
    xmlFreeDoc(m_doc);

  // read xml document w/o memory limits
  // note that XML_PARSE_HUGE is part of an enum in libxml2
  // it is only available in libxml 2.7+
  m_doc = xmlReadMemory(data.data(), data.length(), NULL, NULL, XML_PARSE_HUGE);

  if (m_doc == NULL)
  {
    return false;
  }
  m_root = xmlDocGetRootElement(m_doc);
  if (m_root == NULL)
  {
    return false;
  }
  InFileRoot = std::string("string");
  return true;
}
#endif

//#if defined(HAVE_MPI)
//    xmlChar *xmlbuff;
//    char *charbuff;
//    int buffersize;
//
//    // build an XML tree from a the file;
//    if(OHMMS::Controler()->master()) {
//      m_doc = xmlParseFile(infile.c_str());
//      if (m_doc == NULL) {
//        app_error() << "File " << infile << " is invalid" << std::endl;
//        return false;
//      }
//      xmlDocDumpFormatMemory(m_doc,&xmlbuff,&buffersize,1);
//    }
//
//    OHMMS::Controller.get()()->bcast(buffersize);
//
//    if(OHMMS::Controler()->master()) {
//      charbuff = (char*)xmlbuff;
//    } else {
//      charbuff = new char[buffersize];
//    }
//
//    OHMMS::Controller.get()()->bcast(charbuff,buffersize);
//
//    if(OHMMS::Controller.get()()->master()) {
//      xmlFreeDoc(xmlbuff);
//    } else {
//      m_doc = xmlReadMemory(charbuff, buffersize,
//          "noname.xml", NULL, 0);
//      delete [] charbuff;
//    }
//#else
